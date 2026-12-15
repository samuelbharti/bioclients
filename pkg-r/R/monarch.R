# Monarch Initiative: entity search and the associations between entities.
#
# Endpoint: https://api-v3.monarchinitiative.org/v3/api
#
# Both segments of the entity path are CURIEs, `HGNC:11998` and
# `biolink:GeneToPhenotypicFeatureAssociation`, and Monarch wants the colons
# as they are, not percent-encoded. biohttp's path builder leaves them alone,
# and a test pins that.
#
# Search, association and entity all go to one host. They answer on both
# api-v3.monarchinitiative.org and api.monarchinitiative.org with the same
# payload, and biohttp gives each host its own circuit breaker, so with two
# hosts one host going down would open only half of Monarch's breakers.
# `test-live.R` checks that all three routes answer on the one host.
#
# A search for a gene symbol returns the orthologs under the same symbol as
# the human gene. The help page of monarch_parse_search() covers that, and
# monarch_associations() covers the duplicates a caller gets when it fetches
# both directions.

MONARCH_URL <- "https://api-v3.monarchinitiative.org/v3/api"
MONARCH_WEB <- "https://monarchinitiative.org"

# The association category for gene to phenotype, which the entity route takes
# as a path segment instead of as a parameter.
MONARCH_GENE_PHENOTYPE <- "biolink:GeneToPhenotypicFeatureAssociation"

#' Turn a Monarch search response into a table
#'
#' Needs no network.
#'
#' @section Read the taxon:
#' A gene symbol is not unique across species in Monarch, and a search returns
#' the orthologs alongside the human gene under the same name. `taxon` is the
#' only column that separates them. It is `NA` for a disease or a phenotype,
#' which are not species-scoped.
#'
#' @param body A parsed Monarch `search` response.
#'
#' @return A tibble of `id`, `name`, `category`, `description`, `taxon`, and
#'   `source_url`, one row per match. `NULL` when there are none.
#'
#' @inherit monarch_search references
#'
#' @examples
#' body <- list(items = list(list(
#'   id = "HGNC:3603",
#'   name = "FBN1",
#'   category = "biolink:Gene",
#'   full_name = "fibrillin 1",
#'   in_taxon_label = "Homo sapiens"
#' )))
#' monarch_parse_search(body)
#'
#' @export
monarch_parse_search <- function(body) {
  items <- biohttp::pluck_at(body, "items")
  if (is.null(items) || length(items) == 0) {
    return(NULL)
  }
  id <- col_chr(items, "id")
  # A gene carries full_name as its readable gloss and a disease carries
  # description. Whichever is present says more than neither.
  description <- col_chr(items, "description")
  full_name <- col_chr(items, "full_name")
  description[is.na(description)] <- full_name[is.na(description)]
  tibble::tibble(
    id = id,
    name = col_chr(items, "name"),
    category = col_chr(items, "category"),
    description = description,
    taxon = col_chr(items, "in_taxon_label"),
    source_url = paste0(MONARCH_WEB, "/", id)
  )
}

#' Turn Monarch association records into a table
#'
#' Needs no network.
#'
#' One row per association, as Monarch sent it, with nothing dropped or
#' merged. `publications` is a list column because an association
#' carries any number of them, and `null` and an array both occur.
#'
#' @param body A parsed Monarch association response, or the `items` list from
#'   one. A response is told from a bare list by its names: a response has
#'   them, a list of items does not.
#'
#' @return A tibble of `subject`, `subject_label`, `subject_category`,
#'   `predicate`, `object`, `object_label`, `object_category`,
#'   `primary_knowledge_source`, `knowledge_level`, and `publications`. `NULL`
#'   when there are no associations, including a response whose `items` is
#'   `null` or absent.
#'
#' @inherit monarch_search references
#'
#' @examples
#' body <- list(items = list(list(
#'   subject = "MONDO:0017309",
#'   subject_label = "neonatal Marfan syndrome",
#'   predicate = "biolink:has_phenotype",
#'   object = "HP:0001653",
#'   object_label = "Mitral regurgitation",
#'   publications = NULL
#' )))
#' monarch_parse_associations(body)
#'
#' @export
monarch_parse_associations <- function(body) {
  # A response is a named object, and its rows are in `items`. A fallback to
  # the whole body when `items` is null would turn each top-level key, such as
  # `total`, into a row of NA, so only a bare, unnamed list is read as the rows.
  items <- if (is.null(names(body))) {
    body
  } else {
    biohttp::pluck_at(body, "items")
  }
  if (is.null(items) || length(items) == 0) {
    return(NULL)
  }
  tibble::tibble(
    subject = col_chr(items, "subject"),
    subject_label = col_chr(items, "subject_label"),
    subject_category = col_chr(items, "subject_category"),
    predicate = col_chr(items, "predicate"),
    object = col_chr(items, "object"),
    object_label = col_chr(items, "object_label"),
    object_category = col_chr(items, "object_category"),
    primary_knowledge_source = col_chr(items, "primary_knowledge_source"),
    knowledge_level = col_chr(items, "knowledge_level"),
    publications = lapply(items, function(item) {
      as.character(unlist(
        biohttp::pluck_at(item, "publications", default = list()),
        use.names = FALSE
      ))
    })
  )
}

#' Normalise an HGNC id to the CURIE form Monarch expects
#'
#' Monarch's entity route takes `HGNC:11998`. MyGene returns the bare digits.
#' It is exported because a caller assembling its own entity id needs the same
#' rule.
#'
#' @param hgnc One HGNC id, bare (`"11998"`) or prefixed (`"HGNC:11998"`).
#'   More than one value is an error.
#'
#' @return A single string, or `NULL` when there is nothing usable.
#'
#' @inherit monarch_search references
#'
#' @examples
#' monarch_hgnc_id("11998")
#' monarch_hgnc_id("hgnc:11998")
#'
#' @export
monarch_hgnc_id <- function(hgnc) {
  check_one_value(hgnc, substitute(hgnc), "hgnc", "Call this once per gene.")
  if (length(hgnc) == 0) {
    return(NULL)
  }
  id <- toupper(trimws(as.character(hgnc)))
  id <- sub("^HGNC:", "", id)
  # The id goes into a URL path, so anything that is not one is refused, not
  # turned into a request for some other entity.
  if (!grepl("^[0-9]+$", id)) {
    return(NULL)
  }
  paste0("HGNC:", id)
}

#' Search Monarch for an entity
#'
#' Turns typed text into the entity id the other calls need.
#'
#' @param text Free text, for example a gene symbol or a disease name. One
#'   value; more than one is an error.
#' @param limit Maximum matches to return.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a list of `matches` (the tibble
#'   from [monarch_parse_search()]) and `total`. `total` is Monarch's own count,
#'   not the page size, so a caller can tell how many matches were left out.
#'
#' @references
#' Putman et al. (2024). The Monarch Initiative in 2024: an analytic
#' platform integrating phenotypes, genes and diseases across species.
#' Nucleic Acids Research 52(D1), D938-D949. \doi{10.1093/nar/gkad1082}
#'
#' Service documentation: <https://monarchinitiative.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(monarch_search("Marfan syndrome"))$matches
#' }
#'
#' @export
monarch_search <- function(text, limit = 10, ...) {
  check_one_value(text, substitute(text), "text", "Call this once per search.")
  if (biohttp::is_blank(text)) {
    return(biohttp::status_no_data(
      source = "Monarch",
      detail = "no search text was supplied"
    ))
  }
  res <- biohttp::get_json(
    MONARCH_URL,
    path = "search",
    query = list(q = as.character(text), limit = as.integer(limit)),
    source = "Monarch",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- monarch_parse_search(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "Monarch",
      http = res$http,
      detail = paste0("Monarch found nothing for ", text)
    ))
  }
  biohttp::status_ok(
    data = list(
      matches = parsed,
      total = as.integer(
        biohttp::pluck_at(res$data, "total", default = nrow(parsed))
      )
    ),
    source = "Monarch",
    http = res$http
  )
}

#' Associations with an entity on one end
#'
#' @section One direction per call:
#' `end` picks which end of the association the entity sits on. Both directions
#' are two calls, and concatenating them returns any association that has the
#' entity on both ends twice. Collapsing those, and deciding what to do with
#' the publications on each copy, is left to the caller.
#'
#' @param entity One entity CURIE, for example `"MONDO:0007947"`. More than
#'   one value is an error.
#' @param end `"subject"` or `"object"`.
#' @param limit Maximum associations to return.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [monarch_parse_associations()].
#'
#' @inherit monarch_search references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(monarch_associations("MONDO:0007947"))
#' }
#'
#' @export
monarch_associations <- function(
  entity,
  end = c("subject", "object"),
  limit = 200,
  ...
) {
  end <- match.arg(end)
  check_one_value(
    entity,
    substitute(entity),
    "entity",
    "Call this once per entity."
  )
  if (biohttp::is_blank(entity)) {
    return(biohttp::status_no_data(
      source = "Monarch",
      detail = "no entity id was supplied"
    ))
  }
  query <- list(limit = as.integer(limit))
  query[[end]] <- as.character(entity)
  res <- biohttp::get_json(
    MONARCH_URL,
    path = "association",
    query = query,
    source = "Monarch",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- monarch_parse_associations(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "Monarch",
      http = res$http,
      detail = paste0("Monarch has no associations for ", entity)
    ))
  }
  biohttp::status_ok(data = parsed, source = "Monarch", http = res$http)
}

#' HPO phenotypes Monarch associates with a gene
#'
#' Keyed on the HGNC id, which [mygene_gene()] returns as `hgnc`. The rows come
#' back in the shape [monarch_parse_associations()] describes, so the phenotype
#' term is `object` and its label is `object_label`.
#'
#' @param hgnc One HGNC id, bare or prefixed. See [monarch_hgnc_id()].
#' @param limit Maximum associations to return.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a list of `associations` (the
#'   tibble) and `total`.
#'
#' @inherit monarch_search references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(monarch_gene_phenotypes("11998"))$associations
#' }
#'
#' @export
monarch_gene_phenotypes <- function(hgnc, limit = 50, ...) {
  id <- monarch_hgnc_id(hgnc)
  if (is.null(id)) {
    return(biohttp::status_no_data(
      source = "Monarch",
      detail = "an HGNC id is required for a Monarch gene lookup"
    ))
  }
  res <- biohttp::get_json(
    MONARCH_URL,
    path = paste("entity", id, MONARCH_GENE_PHENOTYPE, sep = "/"),
    query = list(limit = as.integer(limit)),
    source = "Monarch",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- monarch_parse_associations(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "Monarch",
      http = res$http,
      detail = paste0("Monarch has no phenotypes for ", id)
    ))
  }
  biohttp::status_ok(
    data = list(
      associations = parsed,
      total = as.integer(
        biohttp::pluck_at(res$data, "total", default = nrow(parsed))
      )
    ),
    source = "Monarch",
    http = res$http
  )
}
