# DGIdb: curated drug-gene interactions.
#
# The count of curated interactions is a druggability signal for prioritization,
# never a clinical call.
#
# Endpoint: https://dgidb.org/api/graphql

DGIDB_URL <- "https://dgidb.org/api/graphql"
DGIDB_WEB <- "https://dgidb.org/genes"

# `names` takes a list, so dgidb_genes() sends the whole list in one request.
DGIDB_QUERY <- paste(
  "query($names: [String!]) {",
  "  genes(names: $names) {",
  "    nodes { name conceptId interactions { interactionScore } }",
  "  }",
  "}",
  sep = "\n"
)

# The `names` list finds a gene only when DGIdb stores its name in upper case.
# DGIdb stores a few names with a lower-case letter, such as C9orf72, and the
# list finds none of them, in either case. The single `name` argument does
# find them. It matches the start of the name, without case, so it can return
# several genes. Their interactions are then read by concept id.
DGIDB_ID_QUERY <- paste(
  "query($ids: [String!]) {",
  "  genes(conceptIds: $ids) {",
  "    nodes { name conceptId interactions { interactionScore } }",
  "  }",
  "}",
  sep = "\n"
)

# One POST to DGIdb's GraphQL endpoint. Returns the failing envelope in
# `failed` when the request or the query failed.
dgidb_post <- function(query, variables, ...) {
  res <- biohttp::post_json(
    DGIDB_URL,
    body = list(query = query, variables = variables),
    source = "DGIdb",
    ...
  )
  list(res = res, failed = biohttp::graphql_error(res, "DGIdb"))
}

# How many symbols one lookup by name carries. Each symbol is one aliased
# field of the query. DGIdb answers 500 of them in about 3 seconds and needs
# about 24 seconds for 8000, which is close to the timeout.
DGIDB_NAME_CHUNK <- 500L

# The concept ids of the genes whose name equals one of the upper-cased
# `symbols` without case, from one request that sends each symbol through the
# single `name` argument as an aliased field. Only names and concept ids are
# read, because a prefix can match hundreds of genes. Returns `ids`, or
# `failed` with the envelope of a request that failed.
dgidb_ids_by_name <- function(symbols, ...) {
  keys <- paste0("g", seq_along(symbols))
  query <- paste0(
    "query(",
    paste0("$", keys, ": String", collapse = ", "),
    ") {\n",
    paste0(
      "  ",
      keys,
      ": genes(name: $",
      keys,
      ") { nodes { name conceptId } }",
      collapse = "\n"
    ),
    "\n}"
  )
  found <- dgidb_post(query, stats::setNames(as.list(symbols), keys), ...)
  if (!is.null(found$failed)) {
    return(list(failed = found$failed))
  }
  ids <- unlist(lapply(seq_along(symbols), function(i) {
    nodes <- biohttp::pluck_at(found$res$data, "data", keys[i], "nodes")
    if (is.null(nodes) || length(nodes) == 0) {
      return(NULL)
    }
    same <- toupper(col_chr(nodes, "name")) %in% symbols[i]
    col_chr(nodes, "conceptId")[same]
  }))
  list(ids = ids[!is.na(ids)])
}

# The gene nodes for upper-cased `symbols` that the `names` list did not find.
#
# The symbols are looked up by name in requests of DGIDB_NAME_CHUNK symbols.
# One more request reads the interactions of the genes found, by concept id,
# and is sent only when there is one. Returns `nodes`, or `failed` with the
# envelope of a request that failed.
dgidb_find_by_name <- function(symbols, ...) {
  chunks <- split(symbols, ceiling(seq_along(symbols) / DGIDB_NAME_CHUNK))
  ids <- character()
  for (chunk in chunks) {
    found <- dgidb_ids_by_name(chunk, ...)
    if (!is.null(found$failed)) {
      return(list(failed = found$failed))
    }
    ids <- c(ids, found$ids)
  }
  ids <- unique(ids)
  if (length(ids) == 0) {
    return(list(nodes = list()))
  }
  read <- dgidb_post(DGIDB_ID_QUERY, list(ids = as.list(ids)), ...)
  if (!is.null(read$failed)) {
    return(list(failed = read$failed))
  }
  list(
    nodes = biohttp::pluck_at(read$res$data, "data", "genes", "nodes") %||%
      list()
  )
}

#' Turn a DGIdb genes response into a table
#'
#' Needs no network. Rows come back in `symbols` order, one per input.
#'
#' @section Zero counts:
#' A gene DGIdb knows about with no recorded interactions has
#' `interaction_count = 0`: that is an answer, and it means the gene is not
#' currently druggable. A gene DGIdb has never heard of has
#' `interaction_count = NA`: that is an absence of evidence.
#'
#' Collapsing the two would tell a caller that an unknown gene is known not to be
#' druggable, a much stronger claim than the data supports.
#'
#' @param body A parsed DGIdb GraphQL response body.
#' @param symbols The gene symbols that were queried, in the order asked.
#'
#' @return A tibble of `symbol`, `concept_id`, `interaction_count`, and
#'   `source_url`, one row per entry in `symbols`.
#'
#' @inherit dgidb_genes references
#'
#' @examples
#' body <- list(data = list(genes = list(nodes = list(
#'   list(name = "NF1", conceptId = "hgnc:7765", interactions = list(list(), list()))
#' ))))
#' dgidb_parse_genes(body, "NF1")
#'
#' @export
dgidb_parse_genes <- function(body, symbols) {
  nodes <- biohttp::pluck_at(body, "data", "genes", "nodes")
  wanted <- toupper(trimws(as.character(symbols)))
  found <- if (is.null(nodes)) character() else toupper(col_chr(nodes, "name"))

  rows <- lapply(seq_along(wanted), function(i) {
    at <- match(wanted[i], found)
    if (is.na(at)) {
      # DGIdb has never heard of this gene. NA, not 0.
      return(tibble::tibble(
        symbol = wanted[i],
        concept_id = NA_character_,
        interaction_count = NA_integer_,
        source_url = NA_character_
      ))
    }
    node <- nodes[[at]]
    concept <- biohttp::pluck_at(node, "conceptId", default = wanted[i])
    tibble::tibble(
      symbol = wanted[i],
      concept_id = as.character(concept),
      # A gene present with an empty interactions list is a real zero.
      interaction_count = length(
        biohttp::pluck_at(node, "interactions", default = list())
      ),
      source_url = paste0(DGIDB_WEB, "/", concept)
    )
  })
  do.call(rbind, rows)
}

#' Drug-gene interaction counts for many genes
#'
#' One request for the whole list, because DGIdb's `genes` query already takes an
#' array.
#'
#' @section Gene names with a lower-case letter:
#' DGIdb's list query does not find a gene whose name it stores with a
#' lower-case letter, such as C9orf72, in either case. So every symbol the
#' list did not find is looked up again by its single name, 500 symbols to a
#' request, and one more request reads the interactions of the genes found
#' that way. A list DGIdb finds in full costs one request. When one of the
#' extra requests fails, the whole call fails with that request's envelope,
#' because the rows would otherwise read as genes DGIdb does not have.
#'
#' @param symbols Gene symbols, in any case.
#' @param ... Passed to [biohttp::post_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per entry in
#'   `symbols`, in the same order. See [dgidb_parse_genes()] for the columns and
#'   for why an unknown gene is `NA` instead of `0`. `symbol` is the input in
#'   upper case, also for a gene DGIdb names with a lower-case letter.
#'
#' @references
#' Cannon et al. (2024). DGIdb 5.0: rebuilding the drug-gene interaction
#' database for precision medicine and drug discovery platforms.
#' Nucleic Acids Research 52(D1), D1227-D1235. \doi{10.1093/nar/gkad1040}
#'
#' Service documentation: <https://dgidb.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(dgidb_genes(c("NF1", "BRAF")))
#' }
#'
#' @export
dgidb_genes <- function(symbols, ...) {
  cleaned <- vapply(
    symbols,
    function(symbol) clean_symbol(symbol) %||% NA_character_,
    character(1),
    USE.NAMES = FALSE
  )
  usable <- toupper(cleaned[!is.na(cleaned)])
  if (length(usable) == 0) {
    return(biohttp::status_no_data(
      source = "DGIdb",
      detail = "no usable gene symbols were supplied"
    ))
  }
  listed <- dgidb_post(DGIDB_QUERY, list(names = as.list(usable)), ...)
  if (!is.null(listed$failed)) {
    return(listed$failed)
  }
  res <- listed$res
  nodes <- biohttp::pluck_at(res$data, "data", "genes", "nodes") %||% list()
  missed <- setdiff(unique(usable), toupper(col_chr(nodes, "name")))
  if (length(missed) > 0) {
    extra <- dgidb_find_by_name(missed, ...)
    if (!is.null(extra$failed)) {
      return(extra$failed)
    }
    nodes <- c(nodes, extra$nodes)
  }
  biohttp::status_ok(
    data = dgidb_parse_genes(
      list(data = list(genes = list(nodes = nodes))),
      toupper(cleaned)
    ),
    source = "DGIdb",
    http = res$http
  )
}

#' Drug-gene interaction count for one gene
#'
#' Calls [dgidb_genes()] with one symbol.
#'
#' @param symbol A gene symbol.
#' @inheritParams dgidb_genes
#'
#' @return A biohttp envelope whose `data` is a one-row tibble.
#'
#' @inherit dgidb_genes references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(dgidb_gene("NF1"))
#' }
#'
#' @export
dgidb_gene <- function(symbol, ...) {
  dgidb_genes(symbol, ...)
}
