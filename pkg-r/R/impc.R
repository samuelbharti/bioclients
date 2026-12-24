# IMPC: the phenotypes a whole-gene knockout produces in mouse.
#
# The client makes two GETs against the public IMPC Solr, because they go to
# two different cores and the second cannot be reached from a human symbol.
#
# A human gene can have several mouse orthologs: CES1 has eight, Ces1a to
# Ces1h, and IFNA1 has fourteen. The first GET reads all of them and the
# second asks for the phenotypes of all of them in one query.
#
# The `genotype-phenotype` core is keyed by MGI marker accession and has no
# `human_gene_symbol` field. Solr does not reject a query against a field it
# does not have, so `human_gene_symbol:NF1` returns HTTP 200 with zero
# documents, which looks the same as "IMPC found no phenotype for this gene".
# So [impc_gene_phenotypes()] resolves the ortholog through the `gene` core
# first.
#
# Endpoint: https://www.ebi.ac.uk/mi/impc/solr

IMPC_URL <- "https://www.ebi.ac.uk/mi/impc/solr"
IMPC_WEB <- "https://www.mousephenotype.org/data/genes"

# IMPC reports one document per phenotype, sex, zygosity, and parameter, so a
# gene with 4 significant terms can arrive as several hundred rows. This is
# the number of documents asked for per mouse gene.
IMPC_MAX_ROWS <- 500L

# The most mouse orthologs read for one human gene.
IMPC_MAX_ORTHOLOGS <- 100L

# The distinct values of one field for each group of documents, joined with
# "; " in the order they were seen. `groups` is a factor with one level per
# row of the result.
impc_join_values <- function(docs, field, groups) {
  joined <- vapply(
    split(col_chr(docs, field), groups),
    function(values) {
      values <- unique(values[!is.na(values) & nzchar(values)])
      if (length(values) == 0) {
        NA_character_
      } else {
        paste(values, collapse = "; ")
      }
    },
    character(1)
  )
  unname(joined)
}

# The text for `detail` when Solr holds more documents than it sent, or NULL.
impc_unread_detail <- function(body, what) {
  found <- as.integer(num_at(biohttp::pluck_at(body, "response"), "numFound"))
  read <- length(biohttp::pluck_at(body, "response", "docs"))
  if (is.na(found) || found <= read) {
    return(NULL)
  }
  paste0("read ", read, " of ", found, " ", what, " IMPC holds")
}

#' Read the mouse ortholog out of an IMPC gene-core response
#'
#' Needs no network.
#'
#' @param body A parsed IMPC `gene/select` response.
#'
#' @return A tibble of `mgi` and `marker_symbol`, one row per mouse ortholog,
#'   in the order IMPC sent them. Most human genes have one. `NULL` when the
#'   gene has no IMPC mouse ortholog. A document with no usable accession is
#'   left out.
#'
#' @inherit impc_mouse_ortholog references
#'
#' @examples
#' body <- list(response = list(docs = list(
#'   list(mgi_accession_id = "MGI:97306", marker_symbol = "Nf1")
#' )))
#' impc_parse_ortholog(body)
#'
#' @export
impc_parse_ortholog <- function(body) {
  docs <- biohttp::pluck_at(body, "response", "docs")
  if (is.null(docs) || length(docs) == 0) {
    return(NULL)
  }
  mgi <- col_chr(docs, "mgi_accession_id")
  # Everything downstream interpolates this into a Solr query, so a value that
  # is not an accession is refused here before it is sent.
  keep <- !is.na(mgi) & grepl("^MGI:[0-9]+$", mgi) & !duplicated(mgi)
  if (!any(keep)) {
    return(NULL)
  }
  tibble::tibble(
    mgi = mgi[keep],
    marker_symbol = col_chr(docs, "marker_symbol")[keep]
  )
}

#' Turn an IMPC phenotype response into a table
#'
#' Needs no network.
#'
#' @section One row per mouse gene and term:
#' IMPC reports a document per phenotype, sex, zygosity, and parameter
#' combination, so the same term recurs many times over. Rows are collapsed to
#' one per mouse gene and `mp_id`. Counting the raw documents would report a
#' gene's phenotype breadth several times over.
#'
#' A term can be seen in several zygosities and with several alleles. `allele`,
#' `allele_symbol` and `zygosity` each hold every distinct value seen for the
#' term, joined with `"; "` in the order IMPC sent them. `allele` and
#' `allele_symbol` are in the same order. The columns do not say which
#' zygosity was seen with which allele.
#'
#' `mp_id` is an MP term for most phenotypes and an MPATH term for pathology
#' findings. Both appear in the same field.
#'
#' @param body A parsed IMPC `genotype-phenotype/select` response.
#' @param mgi The MGI marker accessions that were queried. Rows are grouped by
#'   mouse gene in this order. One accession is also the gene of a document
#'   that does not name its own.
#'
#' @return A tibble of `mp_id`, `mp_name`, `allele`, `allele_symbol`,
#'   `zygosity`, `source_url`, `mgi`, and `marker_symbol`, one row per mouse
#'   gene and phenotype term. `mgi` and `marker_symbol` name the mouse gene the
#'   row is for. `NULL` when there are none.
#'
#' @inherit impc_mouse_ortholog references
#'
#' @examples
#' body <- list(response = list(docs = list(
#'   list(
#'     mp_term_id = "MP:0011100",
#'     mp_term_name = "preweaning lethality, complete penetrance",
#'     allele_accession_id = "MGI:4364806",
#'     zygosity = "homozygote"
#'   )
#' )))
#' impc_parse_phenotypes(body, "MGI:97306")
#'
#' @export
impc_parse_phenotypes <- function(body, mgi = NA_character_) {
  docs <- biohttp::pluck_at(body, "response", "docs")
  if (is.null(docs) || length(docs) == 0) {
    return(NULL)
  }
  mp_id <- col_chr(docs, "mp_term_id")
  usable <- !is.na(mp_id) & nzchar(mp_id)
  if (!any(usable)) {
    return(NULL)
  }
  docs <- docs[usable]
  mp_id <- mp_id[usable]
  gene <- col_chr(docs, "marker_accession_id")
  if (length(mgi) == 1) {
    gene[is.na(gene)] <- as.character(mgi)
  }
  # One row per mouse gene and term. The same term in two orthologs is two
  # rows, because they are two knockouts.
  key <- paste(gene, mp_id)
  first <- !duplicated(key)
  groups <- factor(key, levels = key[first])
  out <- tibble::tibble(
    mp_id = mp_id[first],
    mp_name = col_chr(docs, "mp_term_name")[first],
    allele = impc_join_values(docs, "allele_accession_id", groups),
    allele_symbol = impc_join_values(docs, "allele_symbol", groups),
    zygosity = impc_join_values(docs, "zygosity", groups),
    source_url = paste0(IMPC_WEB, "/", gene[first]),
    mgi = gene[first],
    marker_symbol = col_chr(docs, "marker_symbol")[first]
  )
  # Solr sends the documents of several genes mixed together. The rows of one
  # gene are put together, in the order the genes were asked for.
  rank <- match(out$mgi, unique(c(as.character(mgi), out$mgi)))
  out[order(rank, seq_along(rank)), ]
}

#' The mouse orthologs IMPC holds for a human gene
#'
#' Most human genes have one mouse ortholog. Some have several: `"CES1"` has
#' eight, Ces1a to Ces1h. All of them are returned, up to 100. If IMPC holds
#' more, the result stays `ok` and `detail` gives the number read and the
#' number IMPC holds.
#'
#' @param symbol A human gene symbol, for example `"NF1"`, in HGNC case. IMPC
#'   matches the case, so `"C9orf72"` is found and `"C9ORF72"` is not.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [impc_parse_ortholog()], one row per mouse ortholog.
#'
#' @references
#' Groza et al. (2023). The International Mouse Phenotyping Consortium:
#' comprehensive knockout phenotyping underpinning the study of human
#' disease. Nucleic Acids Research 51(D1), D1038-D1045.
#' \doi{10.1093/nar/gkac972}
#'
#' Service documentation: <https://www.mousephenotype.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(impc_mouse_ortholog("NF1"))
#' }
#'
#' @export
impc_mouse_ortholog <- function(symbol, ...) {
  cleaned <- clean_symbol(symbol)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "IMPC",
      detail = "no usable gene symbol was supplied"
    ))
  }
  res <- biohttp::get_json(
    IMPC_URL,
    path = "gene/select",
    # The symbol goes into a Solr query expression, so it is stripped to
    # identifier characters first. A colon or a quote in it would otherwise
    # change which field is being searched.
    #
    # It is sent in the case it was given, not upper-cased. The field is
    # case-sensitive: C9orf72 finds MGI:1920455 and C9ORF72 finds nothing.
    query = list(
      q = paste0("human_gene_symbol:", cleaned),
      fl = "mgi_accession_id,marker_symbol",
      rows = IMPC_MAX_ORTHOLOGS,
      wt = "json"
    ),
    source = "IMPC",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- impc_parse_ortholog(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "IMPC",
      http = res$http,
      detail = paste0("IMPC has no mouse ortholog for ", cleaned)
    ))
  }
  biohttp::envelope(
    "ok",
    data = parsed,
    source = "IMPC",
    http = res$http,
    detail = impc_unread_detail(res$data, "mouse orthologs")
  )
}

#' Significant knockout phenotypes IMPC records for a human gene
#'
#' Resolves the mouse orthologs first, then queries the phenotype core by
#' their MGI accessions, because the phenotype core has no human symbol field.
#'
#' A human gene with several mouse orthologs gets the phenotypes of all of
#' them from one query. `"CES1"` has eight orthologs, and the knockouts of
#' four of them have significant phenotypes. The `mgi` and `marker_symbol`
#' columns of `phenotypes` say which mouse gene a row is for.
#'
#' A gene IMPC never phenotyped and a gene phenotyped with no significant
#' abnormality both come back with zero associations, and the response does not
#' distinguish them. Both are `no_data`, never a count of 0.
#'
#' IMPC is asked for up to 500 documents per mouse ortholog. If it holds more,
#' the result stays `ok` and `detail` gives the number of documents read and
#' the number IMPC holds.
#'
#' @param symbol A human gene symbol, for example `"NF1"`.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a list of `mgi`, `marker_symbol`,
#'   `phenotypes` (the tibble from [impc_parse_phenotypes()]), and `source_url`.
#'   `mgi`, `marker_symbol` and `source_url` have one value per mouse ortholog,
#'   which is one value for most genes. They list every ortholog, with or
#'   without a phenotype.
#'
#' @inherit impc_mouse_ortholog references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(impc_gene_phenotypes("NF1"))$phenotypes
#' }
#'
#' @export
impc_gene_phenotypes <- function(symbol, ...) {
  ortholog <- impc_mouse_ortholog(symbol, ...)
  if (!isTRUE(ortholog$ok)) {
    return(ortholog)
  }
  mgi <- ortholog$data$mgi
  res <- biohttp::get_json(
    IMPC_URL,
    path = "genotype-phenotype/select",
    query = list(
      # All the orthologs go into one query. impc_parse_ortholog() lets
      # through accessions only, so nothing here can leave the quotes.
      q = paste0(
        "marker_accession_id:(",
        paste0("\"", mgi, "\"", collapse = " OR "),
        ")"
      ),
      fl = paste(
        "marker_accession_id",
        "marker_symbol",
        "mp_term_id",
        "mp_term_name",
        "allele_accession_id",
        "allele_symbol",
        "zygosity",
        sep = ","
      ),
      rows = IMPC_MAX_ROWS * length(mgi),
      wt = "json"
    ),
    source = "IMPC",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- impc_parse_phenotypes(res$data, mgi)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "IMPC",
      http = res$http,
      detail = paste0(
        "IMPC records no significant phenotype for ",
        paste(mgi, collapse = ", ")
      )
    ))
  }
  # A document names its gene by symbol. One that does not takes the symbol
  # the gene core gave for the accession.
  unnamed <- is.na(parsed$marker_symbol)
  parsed$marker_symbol[unnamed] <- ortholog$data$marker_symbol[
    match(parsed$mgi[unnamed], mgi)
  ]
  unread <- c(
    ortholog$detail,
    impc_unread_detail(res$data, "phenotype documents")
  )
  biohttp::envelope(
    "ok",
    data = list(
      mgi = mgi,
      marker_symbol = ortholog$data$marker_symbol,
      phenotypes = parsed,
      source_url = paste0(IMPC_WEB, "/", mgi)
    ),
    source = "IMPC",
    http = res$http,
    detail = if (length(unread) > 0) paste(unread, collapse = ". ")
  )
}
