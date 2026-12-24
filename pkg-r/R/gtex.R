# GTEx Portal: median gene expression across tissues.
#
# Endpoint: https://gtexportal.org/api/v2

GTEX_URL <- "https://gtexportal.org/api/v2"
GTEX_WEB <- "https://gtexportal.org/home/gene"

# GTEx v8 is what the versioned GENCODE ids in the reference endpoint belong to.
# Changing this without changing where the ids come from returns nothing.
GTEX_DATASET <- "gtex_v8"

# The most gene ids of one symbol that are asked for their expression, and the
# most that `detail` names. Y_RNA is the name of 756 genes in GENCODE v26.
GTEX_MAX_IDS <- 5L

#' Turn a GTEx gene-reference response into a table
#'
#' Needs no network.
#'
#' @param body A parsed GTEx `reference/gene` response.
#'
#' @return A tibble of `symbol`, `gencode_id`, `entrez`, `chromosome`, and
#'   `gene_type`. `NULL` when the gene is not in the reference.
#'
#' @inherit gtex_gene_reference references
#'
#' @examples
#' body <- list(data = list(list(
#'   geneSymbol = "TP53", gencodeId = "ENSG00000141510.16", entrezGeneId = 7157
#' )))
#' gtex_parse_reference(body)
#'
#' @export
gtex_parse_reference <- function(body) {
  rows <- biohttp::pluck_at(body, "data")
  if (is.null(rows) || length(rows) == 0) {
    return(NULL)
  }
  tibble::tibble(
    symbol = col_chr(rows, "geneSymbol"),
    gencode_id = col_chr(rows, "gencodeId"),
    entrez = col_chr(rows, "entrezGeneId"),
    chromosome = col_chr(rows, "chromosome"),
    gene_type = col_chr(rows, "geneType")
  )
}

#' Turn a GTEx median-expression response into a table
#'
#' Needs no network. Tissue ids arrive underscore-separated
#' (`Adipose_Subcutaneous`) and are returned both raw and as a readable label.
#'
#' @param body A parsed GTEx `expression/medianGeneExpression` response.
#'
#' @return A tibble of `tissue_id`, `tissue`, `median_tpm`, and `gencode_id`.
#'   Rows with no median are dropped. `NULL` when there is nothing usable.
#'
#' @inherit gtex_gene_reference references
#'
#' @examples
#' body <- list(data = list(list(
#'   median = 22.459, tissueSiteDetailId = "Adipose_Subcutaneous",
#'   gencodeId = "ENSG00000141510.16", unit = "TPM"
#' )))
#' gtex_parse_expression(body)
#'
#' @export
gtex_parse_expression <- function(body) {
  rows <- biohttp::pluck_at(body, "data")
  if (is.null(rows) || length(rows) == 0) {
    return(NULL)
  }
  tissue_id <- col_chr(rows, "tissueSiteDetailId")
  out <- tibble::tibble(
    tissue_id = tissue_id,
    tissue = gsub("_", " ", tissue_id),
    median_tpm = col_num(rows, "median"),
    gencode_id = col_chr(rows, "gencodeId")
  )
  out <- out[!is.na(out$median_tpm), , drop = FALSE]
  if (nrow(out) == 0) {
    return(NULL)
  }
  out
}

#' Resolve a gene to GTEx's versioned GENCODE id
#'
#' @section Versioned ids:
#' GTEx expression queries need a versioned GENCODE id such as
#' `ENSG00000141510.16`. MyGene and most other sources return the unversioned
#' `ENSG00000141510`, and GTEx returns nothing for it. There is no way to derive
#' the version, so it has to be looked up here first.
#'
#' This is the reason a GTEx expression lookup costs two requests.
#'
#' An Ensembl gene id is looked up without its version, so
#' `"ENSG00000141510.17"` finds the `ENSG00000141510.16` that GTEx v8 holds.
#'
#' @section Gene names:
#' GTEx v8 names genes as GENCODE v26 did in 2017. A symbol approved later is
#' not known: `"SEPTIN9"` is `no_data` and its older name `"SEPT9"` is found.
#' The Ensembl gene id of a renamed gene still works.
#'
#' Some symbols have two gene ids in GENCODE v26, so the table can have more
#' than one row. A name shared by many genes has more ids than one page holds:
#' `"Y_RNA"` has 756. The first page is returned, and `detail` gives the number
#' GTEx lists.
#'
#' @param gene A gene symbol or an Ensembl gene id, with or without its
#'   version.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [gtex_parse_reference()].
#'
#' @references
#' The GTEx Consortium (2020). The GTEx Consortium atlas of genetic
#' regulatory effects across human tissues. Science 369(6509), 1318-1330.
#' \doi{10.1126/science.aaz1776}
#'
#' Service documentation: <https://gtexportal.org/home/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(gtex_gene_reference("TP53"))$gencode_id
#' }
#'
#' @export
gtex_gene_reference <- function(gene, ...) {
  gtex_reference_lookup(gene, ...)$res
}

# The reference lookup: the envelope, and in `listed` the number of gene ids
# GTEx holds for the gene. One page is read. `listed` comes from the paging
# block, and it is larger than the rows read when a name is shared by more
# genes than a page holds.
gtex_reference_lookup <- function(gene, ...) {
  cleaned <- clean_symbol(gene)
  if (is.null(cleaned)) {
    res <- biohttp::status_no_data(
      source = "GTEx",
      detail = "no usable gene identifier was supplied"
    )
    return(list(res = res, listed = 0))
  }
  # The lookup matches a versioned id only at the version GTEx holds, and it
  # matches the bare id at any version.
  cleaned <- strip_gene_version(cleaned)
  res <- biohttp::get_json(
    GTEX_URL,
    path = "reference/gene",
    query = list(geneId = cleaned),
    source = "GTEx",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(list(res = res, listed = 0))
  }
  parsed <- gtex_parse_reference(res$data)
  if (is.null(parsed)) {
    detail <- paste0("GTEx has no reference entry for ", cleaned)
    if (!grepl("^ENSG[0-9]+", cleaned, ignore.case = TRUE)) {
      # The client cannot map a new symbol to its 2017 name, so it says where
      # the names come from.
      detail <- paste0(
        detail,
        ". GTEx v8 uses the gene names of GENCODE v26, from 2017, so a symbol",
        " approved later is not known. For a renamed gene, pass its Ensembl",
        " gene id"
      )
    }
    res <- biohttp::status_no_data(
      source = "GTEx",
      http = res$http,
      detail = detail
    )
    return(list(res = res, listed = 0))
  }
  listed <- as.numeric(biohttp::pluck_at(
    res$data,
    "paging_info",
    "totalNumberOfItems",
    default = NA
  ))
  if (is.na(listed) || listed <= nrow(parsed)) {
    out <- biohttp::status_ok(data = parsed, source = "GTEx", http = res$http)
    return(list(res = out, listed = nrow(parsed)))
  }
  out <- biohttp::envelope(
    "ok",
    data = parsed,
    source = "GTEx",
    http = res$http,
    detail = paste0(
      "GTEx lists ",
      listed,
      " gene ids for ",
      cleaned,
      ". The first ",
      nrow(parsed),
      " are returned"
    )
  )
  list(res = out, listed = listed)
}

# The median expression of one versioned GENCODE id, in one request.
gtex_expression_one <- function(gencode_id, dataset, ...) {
  res <- biohttp::get_json(
    GTEX_URL,
    path = "expression/medianGeneExpression",
    query = list(
      gencodeId = gencode_id,
      # Both of these are required. Omitting datasetId returns nothing, and so
      # does an unversioned gencodeId.
      datasetId = dataset,
      itemsPerPage = 100
    ),
    source = "GTEx",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- gtex_parse_expression(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "GTEx",
      http = res$http,
      detail = paste0("GTEx has no expression data for ", gencode_id)
    ))
  }
  biohttp::status_ok(data = parsed, source = "GTEx", http = res$http)
}

# The gene ids of a symbol, in the order they are asked for their expression:
# protein-coding genes first, then the other types, each in GTEx's order.
#
# A gene in the pseudoautosomal region is listed twice, as ENSG00000002586.18
# and ENSG00000002586.18_PAR_Y. They are one gene, and GTEx v8 holds a median
# of zero in every tissue for the _PAR_Y id, so that id is set aside when its
# base id is listed too.
# `askable` is the number of ids that are not set aside. They come first.
gtex_order_candidates <- function(reference) {
  known <- !is.na(reference$gencode_id) & nzchar(reference$gencode_id)
  rows <- reference[known & !duplicated(reference$gencode_id), ]
  y_copy <- grepl("_PAR_Y$", rows$gencode_id) &
    sub("_PAR_Y$", "", rows$gencode_id) %in% rows$gencode_id
  coding <- rows$gene_type %in% "protein coding"
  rows <- rows[order(y_copy, !coding), ]
  list(rows = rows, askable = sum(!y_copy))
}

# The expression of a symbol that GENCODE v26 lists under several gene ids.
#
# The first id listed is not a safe pick. For ELFN2 it is a non-coding gene
# that overlaps the protein-coding one, and for MATR3 it is an id with no
# expression data. The ids are asked one at a time, in the order of
# gtex_order_candidates(), and the first with a median above zero is used. An
# id whose medians are all zero is used only when no id asked has a median
# above zero. At most GTEX_MAX_IDS ids are asked.
#
# `candidates` is the result of gtex_order_candidates(), and `listed` is the
# number of gene ids GTEx holds for the symbol.
gtex_expression_pick <- function(candidates, listed, dataset, ...) {
  rows <- candidates$rows
  ids <- rows$gencode_id
  state <- rep("not asked", length(ids))
  results <- list()
  chosen <- NA_integer_
  asked <- seq_len(min(candidates$askable, GTEX_MAX_IDS))
  for (i in asked) {
    res <- gtex_expression_one(ids[i], dataset, ...)
    # A pick made from the ids that did answer could be the wrong gene, so a
    # failed request fails the call.
    if (!isTRUE(res$ok) && !identical(res$status, "no_data")) {
      return(res)
    }
    results[[i]] <- res
    if (!isTRUE(res$ok)) {
      state[i] <- "no expression data"
    } else if (any(res$data$median_tpm > 0)) {
      state[i] <- "used"
      chosen <- i
      break
    } else {
      state[i] <- "all medians zero"
    }
  }
  n_asked <- sum(state != "not asked")
  if (is.na(chosen)) {
    chosen <- which(state == "all medians zero")[1]
  }
  symbol <- rows$symbol[1]
  listed <- max(listed, length(ids))
  if (is.na(chosen)) {
    detail <- paste0(
      "GTEx has no expression data for ",
      symbol,
      ". Gene ids asked: ",
      paste(ids[asked], collapse = ", ")
    )
    if (n_asked < listed) {
      detail <- paste0(detail, " (", n_asked, " of ", listed, " listed)")
    }
    return(biohttp::status_no_data(
      source = "GTEx",
      http = results[[1]]$http,
      detail = detail
    ))
  }
  biohttp::envelope(
    "ok",
    data = results[[chosen]]$data,
    source = "GTEx",
    http = results[[chosen]]$http,
    detail = gtex_pick_detail(rows, state, chosen, listed)
  )
}

# The `detail` of a pick: how many ids GTEx lists, how many were read and
# asked, the id used, and the ids not used. At most GTEX_MAX_IDS ids are named.
gtex_pick_detail <- function(rows, state, chosen, listed) {
  ids <- rows$gencode_id
  gene_type <- ifelse(is.na(rows$gene_type), "type not given", rows$gene_type)
  detail <- paste0("GTEx lists ", listed, " gene ids for ", rows$symbol[1])
  if (listed > length(ids)) {
    detail <- paste0(detail, ", and ", length(ids), " of them were read")
  }
  if (length(ids) > GTEX_MAX_IDS) {
    detail <- paste0(
      detail,
      ". Expression was asked for ",
      sum(state != "not asked"),
      " of them"
    )
  }
  used <- gene_type[chosen]
  if (state[chosen] == "all medians zero") {
    used <- paste0(used, ", all medians zero")
  }
  others <- setdiff(seq_along(ids), chosen)
  named <- utils::head(others, GTEX_MAX_IDS - 1L)
  not_used <- paste0(
    ids[named],
    " (",
    gene_type[named],
    ", ",
    state[named],
    ")"
  )
  more <- listed - 1L - length(named)
  paste0(
    detail,
    ". ",
    ids[chosen],
    " (",
    used,
    ") is used. Not used: ",
    paste(not_used, collapse = ", "),
    if (more > 0) paste0(", and ", more, " more")
  )
}

#' Median expression across tissues
#'
#' Makes two requests: one to resolve the versioned GENCODE id, one for the
#' expression.
#' See [gtex_gene_reference()] for why the first is unavoidable.
#'
#' Pass `gencode_id` directly to skip the lookup when you already have a
#' versioned id.
#'
#' @section Several gene ids for one symbol:
#' GENCODE v26 lists two gene ids under some symbols, and the first one is not
#' always the gene that is meant. For `"ELFN2"` it is a non-coding gene that
#' overlaps the protein-coding one, and for `"MATR3"` it is an id with no
#' expression data.
#'
#' The ids are asked for their expression one at a time, protein-coding genes
#' first and then in GTEx's order, and the first id with a median above zero is
#' used. Each id asked costs one request. An id whose medians are all zero is
#' used only when no id asked has a median above zero. `detail` names the id
#' that was used and the ids that were not. Pass one of them as `gencode_id` to
#' read it instead.
#'
#' A gene in the pseudoautosomal region, such as `"CD99"`, is listed with a
#' second id that ends in `_PAR_Y`. GTEx v8 holds zero in every tissue for it,
#' and it is not asked when the base id is listed too.
#'
#' At most 5 ids are asked. A name shared by many genes, such as `"Y_RNA"`
#' with 756 ids, returns the first id with expression among the first 5, and
#' `detail` gives the number listed and the number asked.
#'
#' @param gene A gene symbol or an Ensembl gene id, with or without its
#'   version. Ignored when `gencode_id` is given.
#' @param gencode_id A versioned GENCODE id, for example `"ENSG00000141510.16"`.
#' @param dataset The GTEx dataset. Use the one the reference id came from.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [gtex_parse_expression()].
#'
#' @inherit gtex_gene_reference references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(gtex_median_expression("TP53"))
#' }
#'
#' @export
gtex_median_expression <- function(
  gene = NULL,
  gencode_id = NULL,
  dataset = GTEX_DATASET,
  ...
) {
  if (!biohttp::is_blank(gencode_id)) {
    return(gtex_expression_one(gencode_id, dataset, ...))
  }
  lookup <- gtex_reference_lookup(gene, ...)
  if (!isTRUE(lookup$res$ok)) {
    return(lookup$res)
  }
  candidates <- gtex_order_candidates(lookup$res$data)
  if (candidates$askable == 0) {
    return(biohttp::status_no_data(
      source = "GTEx",
      detail = "could not resolve a versioned GENCODE id"
    ))
  }
  if (candidates$askable == 1) {
    return(gtex_expression_one(candidates$rows$gencode_id[1], dataset, ...))
  }
  gtex_expression_pick(candidates, lookup$listed, dataset, ...)
}
