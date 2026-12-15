# Reactome: the curated pathways a gene participates in.
#
# The client makes one GET to the HGNC mapping, which takes the gene symbol
# directly, so no identifier resolution is needed first.
#
# Reactome answers with a top-level JSON array, not an object wrapping one. A
# parser reaching for a `results` or `pathways` key finds nothing and reports
# every gene as having no pathways.
#
# Endpoint: https://reactome.org/ContentService

REACTOME_URL <- "https://reactome.org/ContentService"
REACTOME_WEB <- "https://reactome.org/content/detail"

#' Turn a Reactome pathway array into a table
#'
#' Needs no network.
#'
#' @param body A parsed Reactome pathways response, which is a bare array.
#'
#' @return A tibble of `pathway_id`, `name`, `in_disease`, and `source_url`, one
#'   row per pathway. `NULL` when the gene has none.
#'
#' @inherit reactome_pathways references
#'
#' @examples
#' body <- list(list(
#'   stId = "R-HSA-5658442",
#'   displayName = "Regulation of RAS by GAPs",
#'   isInDisease = FALSE
#' ))
#' reactome_parse_pathways(body)
#'
#' @export
reactome_parse_pathways <- function(body) {
  if (is.null(body) || length(body) == 0) {
    return(NULL)
  }
  pathway_id <- col_chr(body, "stId")
  keep <- !is.na(pathway_id) & nzchar(pathway_id)
  if (!any(keep)) {
    return(NULL)
  }
  records <- body[keep]
  # Subset once, outside tibble(). Inside it, `pathway_id` names the column
  # just built, so pathway_id[keep] there would subset the kept ids a second
  # time.
  kept <- pathway_id[keep]
  tibble::tibble(
    pathway_id = kept,
    name = trimws(col_chr(records, "displayName")),
    # Reactome's own flag for a pathway that represents disease biology. It is
    # a property of the pathway, not a judgement about this gene.
    in_disease = vapply(
      records,
      function(rec) {
        isTRUE(biohttp::pluck_at(rec, "isInDisease", default = FALSE))
      },
      logical(1)
    ),
    source_url = paste0(REACTOME_WEB, "/", kept)
  )
}

#' Reactome pathways for a gene symbol
#'
#' @param symbol A gene symbol, for example `"NF1"`.
#' @param species The NCBI taxon id. Defaults to human.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [reactome_parse_pathways()].
#'
#' @references
#' Milacic et al. (2024). The Reactome Pathway Knowledgebase 2024.
#' Nucleic Acids Research 52(D1), D672-D678. \doi{10.1093/nar/gkad1025}
#'
#' Service documentation: <https://reactome.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(reactome_pathways("NF1"))
#' }
#'
#' @export
reactome_pathways <- function(symbol, species = 9606, ...) {
  cleaned <- clean_symbol(symbol)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "Reactome",
      detail = "no usable gene symbol was supplied"
    ))
  }
  sym <- toupper(cleaned)
  res <- biohttp::get_json(
    REACTOME_URL,
    path = paste0("data/mapping/HGNC/", sym, "/pathways"),
    query = list(species = species),
    source = "Reactome",
    ...
  )
  # Reactome answers 404 for a gene it maps but has no pathways for. That 404
  # means the source has nothing, so it is no_data and not an error.
  if (identical(res$http, 404L)) {
    return(biohttp::status_no_data(
      source = "Reactome",
      http = res$http,
      detail = paste0("Reactome has no pathways for ", sym)
    ))
  }
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- reactome_parse_pathways(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "Reactome",
      http = res$http,
      detail = paste0("Reactome has no pathways for ", sym)
    ))
  }
  biohttp::status_ok(data = parsed, source = "Reactome", http = res$http)
}
