# Ensembl REST: VEP by variant id, and the gene model.
#
# vep.R posts genomic regions to `vep/homo_sapiens/region` in batches of 200.
# This file covers `vep/human/id/<rsid>`, which takes a variant id and answers
# for one variant, and `lookup/id/<id>?expand=1`, which returns a gene's
# transcripts and exons. Use vep.R when the coordinates are in hand, and this
# file when an rsID or a gene id is.
#
# Endpoint: https://rest.ensembl.org

ENSEMBL_URL <- "https://rest.ensembl.org"

# The sequences of the reference assembly. Every other sequence name Ensembl
# reports a variant on is an alternate haplotype or a patch.
ENSEMBL_REFERENCE_REGIONS <- c(as.character(1:22), "X", "Y", "MT")

#' Turn Ensembl transcript consequences into a table
#'
#' Needs no network.
#'
#' Every consequence is returned with its `biotype`, non-coding ones included,
#' so the caller can filter on `biotype`.
#'
#' A record for an rsID with several alternate alleles lists each transcript
#' once per allele. `variant_allele` says which allele a row is for.
#'
#' @param consequences The `transcript_consequences` array from a VEP record.
#'
#' @return A tibble of `gene`, `gene_id`, `transcript`, `biotype`,
#'   `consequence`, `impact`, `sift`, `polyphen`, and `variant_allele`. `NULL`
#'   when there are none.
#'
#' @inherit ensembl_vep_id references
#'
#' @examples
#' ensembl_parse_consequences(list(list(
#'   gene_symbol = "BRAF",
#'   transcript_id = "ENST00000646891",
#'   biotype = "protein_coding",
#'   consequence_terms = list("missense_variant"),
#'   impact = "MODERATE",
#'   variant_allele = "T"
#' )))
#'
#' @export
ensembl_parse_consequences <- function(consequences) {
  if (is.null(consequences) || length(consequences) == 0) {
    return(NULL)
  }
  tibble::tibble(
    gene = col_chr(consequences, "gene_symbol"),
    gene_id = col_chr(consequences, "gene_id"),
    transcript = col_chr(consequences, "transcript_id"),
    biotype = col_chr(consequences, "biotype"),
    # A transcript can carry several terms. They are joined with ", ", so none
    # is lost.
    consequence = vapply(
      consequences,
      function(rec) {
        terms <- biohttp::pluck_at(rec, "consequence_terms")
        if (is.null(terms) || length(terms) == 0) {
          return(NA_character_)
        }
        paste(as.character(unlist(terms, use.names = FALSE)), collapse = ", ")
      },
      character(1)
    ),
    impact = col_chr(consequences, "impact"),
    sift = col_chr(consequences, "sift_prediction"),
    polyphen = col_chr(consequences, "polyphen_prediction"),
    variant_allele = col_chr(consequences, "variant_allele")
  )
}

# The VEP id endpoint answers with an array of records. Taking [[1]] blindly
# breaks on a body that is already a single record, because [[1]] then returns
# the first field of it, and a string parses to a row of NA, not to an error.
# Only a record has named fields, so names separate the two.
#
# The array holds one record per location of the variant. An rsID in the MHC,
# such as rs9264942, is on chromosome 6 and on several alternate haplotypes of
# it, and each haplotype has its own alleles, transcripts and consequences.
# The first record on a reference chromosome is the one returned. When none is
# on a reference chromosome, the first record is.
ensembl_first_record <- function(body) {
  if (is.null(body) || length(body) == 0) {
    return(NULL)
  }
  if (!is.null(names(body)) && any(nzchar(names(body)))) {
    return(body)
  }
  regions <- vapply(
    body,
    function(record) {
      if (is.list(record)) chr_at(record, "seq_region_name") else NA_character_
    },
    character(1)
  )
  on_reference <- which(regions %in% ENSEMBL_REFERENCE_REGIONS)
  body[[if (length(on_reference) > 0) on_reference[[1]] else 1L]]
}

#' Turn an Ensembl VEP record into a result
#'
#' Needs no network.
#'
#' @param record One element of a VEP response.
#'
#' @return A list of `most_severe`, `assembly`, `consequences` (the tibble
#'   from [ensembl_parse_consequences()]), and `allele_string`. `allele_string`
#'   lists the alleles of the record, reference first, as in `"A/C/G/T"`.
#'   `most_severe` is the most severe consequence over every alternate allele
#'   in it. It is `NA` when Ensembl answers `"?"`, which it does for an id
#'   with no alleles it can read, such as the COSMIC id `COSV56056643`. `NULL`
#'   when the record is empty.
#'
#' @inherit ensembl_vep_id references
#'
#' @examples
#' ensembl_parse_vep(list(
#'   most_severe_consequence = "missense_variant",
#'   assembly_name = "GRCh38",
#'   allele_string = "A/C/G/T"
#' ))
#'
#' @export
ensembl_parse_vep <- function(record) {
  if (is.null(record) || length(record) == 0) {
    return(NULL)
  }
  list(
    # "?" is how VEP writes the consequence of alleles it cannot read. It is
    # no consequence term.
    most_severe = vep_consequence_term(
      chr_at(record, "most_severe_consequence")
    ),
    assembly = chr_at(record, "assembly_name"),
    consequences = ensembl_parse_consequences(
      biohttp::pluck_at(record, "transcript_consequences")
    ),
    allele_string = chr_at(record, "allele_string")
  )
}

#' Turn an Ensembl gene lookup into a gene model
#'
#' Needs no network.
#'
#' @section Exon numbering follows the strand:
#' Exons are sorted by genomic coordinate and then numbered in transcription
#' order. On the minus strand that means the highest-coordinate exon is exon 1.
#' Numbering by coordinate alone would put exon 1 at the wrong end of every
#' minus-strand gene.
#'
#' @param record A parsed `lookup/id` response fetched with `expand=1`.
#'
#' @return A list of `transcript`, `strand`, `region`, `gene_start`,
#'   `gene_end`, and `exons`, a tibble of `start`, `end`, and `number` sorted by
#'   `start`. `NULL` when the record carries no transcript with exons.
#'
#' @inherit ensembl_vep_id references
#'
#' @examples
#' record <- list(
#'   seq_region_name = "17", start = 1, end = 900,
#'   Transcript = list(list(
#'     id = "ENST1", is_canonical = 1, strand = -1,
#'     Exon = list(list(start = 800, end = 900), list(start = 1, end = 100))
#'   ))
#' )
#' ensembl_parse_gene_model(record)$exons
#'
#' @export
ensembl_parse_gene_model <- function(record) {
  transcripts <- biohttp::pluck_at(record, "Transcript")
  if (is.null(transcripts) || length(transcripts) == 0) {
    return(NULL)
  }
  canonical <- Filter(
    function(tx) isTRUE(as.logical(biohttp::pluck_at(tx, "is_canonical"))),
    transcripts
  )
  tx <- if (length(canonical) > 0) canonical[[1]] else transcripts[[1]]
  exons <- biohttp::pluck_at(tx, "Exon")
  if (is.null(exons) || length(exons) == 0) {
    return(NULL)
  }
  start <- col_num(exons, "start")
  end <- col_num(exons, "end")
  keep <- !is.na(start) & !is.na(end)
  if (!any(keep)) {
    return(NULL)
  }
  start <- start[keep]
  end <- end[keep]
  order_by_start <- order(start)
  start <- start[order_by_start]
  end <- end[order_by_start]
  strand <- num_at(tx, "strand")
  # See the section above: transcription order, not coordinate order.
  number <- if (isTRUE(strand < 0)) {
    rev(seq_along(start))
  } else {
    seq_along(start)
  }
  list(
    transcript = chr_at(tx, "id"),
    strand = strand,
    region = chr_at(record, "seq_region_name"),
    gene_start = num_at(record, "start", default = min(start)),
    gene_end = num_at(record, "end", default = max(end)),
    exons = tibble::tibble(start = start, end = end, number = number)
  )
}

#' Run VEP for a variant id
#'
#' @section An rsID does not identify an allele:
#' The same caveat applies to [gnomad_frequency()] and
#' [clinvar_classification()].
#' `7:g.140753336A>T` and `7:g.140753336A>C` share `rs113488022`, so Ensembl
#' answers for every alternate allele of the rsID in one record. The result
#' covers all of them: `allele_string` lists the alleles, reference first,
#' `consequences` has one row per transcript and allele, and its
#' `variant_allele` column says which allele a row is for. `most_severe` is
#' the most severe consequence over all the alleles. Filter `consequences` on
#' `variant_allele` to read one allele, or post coordinates with
#' [vep_variants()].
#'
#' @section An rsID at several locations:
#' Ensembl sends one record per location. An rsID in the MHC, such as
#' `rs9264942`, is on chromosome 6 and on alternate haplotypes of it, and each
#' of those has its own alleles and consequences. The record on a reference
#' chromosome (1 to 22, X, Y or MT) is the one returned. When no record is on
#' a reference chromosome, the first one is returned.
#'
#' @param rsid A variant id, for example `"rs113488022"`. One value: more than
#'   one is an error.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the list described in
#'   [ensembl_parse_vep()].
#'
#' @references
#' Dyer et al. (2025). Ensembl 2025. Nucleic Acids Research 53(D1),
#' D948-D957. \doi{10.1093/nar/gkae1071}
#'
#' Service documentation: <https://rest.ensembl.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(ensembl_vep_id("rs113488022"))$consequences
#' }
#'
#' @export
ensembl_vep_id <- function(rsid, ...) {
  check_one_value(rsid, quote(rsid), "rsid", "Call this once per variant.")
  id <- trimws(as.character(rsid %||% ""))
  # The id goes into the path, so anything that is not a variant id is refused
  # before a request is made.
  if (length(id) == 0 || !grepl("^[A-Za-z0-9_.:-]+$", id)) {
    return(biohttp::status_no_data(
      source = "Ensembl VEP",
      detail = "a variant id is required, for example rs113488022"
    ))
  }
  res <- biohttp::get_json(
    ENSEMBL_URL,
    # `content-type` is a query parameter here, not a header. Without it,
    # Ensembl serves its HTML browser page with HTTP 200, so the call looks like
    # a success until the JSON parser hits the first tag.
    path = paste0("vep/human/id/", id),
    query = list(`content-type` = "application/json"),
    source = "Ensembl VEP",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- ensembl_parse_vep(ensembl_first_record(res$data))
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "Ensembl VEP",
      http = res$http,
      detail = paste0("Ensembl VEP has no record for ", id)
    ))
  }
  biohttp::status_ok(data = parsed, source = "Ensembl VEP", http = res$http)
}

#' The exon model for a gene
#'
#' @param gene_id An Ensembl gene id, for example `"ENSG00000157764"`. A
#'   version, as in `"ENSG00000157764.14"`, is dropped before the lookup,
#'   because Ensembl answers a versioned id with HTTP 400. A transcript id is
#'   `no_data` and is not sent: the model is the canonical transcript of a
#'   gene, so the gene id is what selects it. One value: more than one is an
#'   error.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the list described in
#'   [ensembl_parse_gene_model()].
#'
#' @inherit ensembl_vep_id references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(ensembl_gene_model("ENSG00000157764"))$exons
#' }
#'
#' @export
ensembl_gene_model <- function(gene_id, ...) {
  check_one_value(
    gene_id,
    quote(gene_id),
    "gene_id",
    "Call this once per gene."
  )
  id <- trimws(as.character(gene_id %||% ""))
  # Ensembl answers a transcript id with a transcript record, which has no
  # Transcript array, so the model comes out empty and reads as a gene with no
  # exons. It is the wrong kind of id, so it is not sent, and the detail says
  # which kind is wanted.
  # Only ENST and digits, with or without a version, is read as a transcript
  # id. A looser test takes a gene tree id such as ENSGT00390000000000 for
  # one.
  if (length(id) == 1 && grepl("^ENST[0-9]+(\\.[0-9]+)?$", id)) {
    return(biohttp::status_no_data(
      source = "Ensembl",
      detail = paste0(
        "`gene_id` has to be an Ensembl gene id such as ENSG00000157764, and ",
        id,
        " is a transcript id"
      )
    ))
  }
  if (length(id) == 0 || !grepl("^ENS[A-Z]*G[0-9.]+$", id)) {
    return(biohttp::status_no_data(
      source = "Ensembl",
      detail = "an Ensembl gene id is required for the gene model"
    ))
  }
  # Ensembl and VEP write ids with a version, and lookup/id answers HTTP 400
  # for one.
  id <- sub("\\.[0-9]+$", "", id)
  res <- biohttp::get_json(
    ENSEMBL_URL,
    path = paste0("lookup/id/", id),
    # expand=1 is what makes Ensembl send the transcripts and their exons. The
    # response is otherwise a bare gene record and the model comes out empty.
    query = list(expand = 1, `content-type` = "application/json"),
    source = "Ensembl",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- ensembl_parse_gene_model(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "Ensembl",
      http = res$http,
      detail = paste0("Ensembl returned no exon model for ", id)
    ))
  }
  biohttp::status_ok(data = parsed, source = "Ensembl", http = res$http)
}
