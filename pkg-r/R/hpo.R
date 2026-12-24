# Human Phenotype Ontology: term search, term lookup, and the diseases and
# phenotypes HPO associates with a gene.
#
# None of the three endpoints needs a key. JAX takes HP ids in the path and
# answers one term per request, so there is nothing to batch.
#
# The gene annotation path is `network/annotation/NCBIGene:<id>`, and the id
# has to be the numeric Entrez gene id.
#
# Endpoint: https://ontology.jax.org/api

HPO_URL <- "https://ontology.jax.org/api"
HPO_WEB <- "https://ontology.jax.org/app/browse/gene"
HPO_TERM_WEB <- "https://hpo.jax.org/browse/term"

# The most terms a search sends. JAX sends 100 for a larger `limit`, with no
# error, and its `totalCount` stops at 100 too. So a larger `limit` goes out
# as 100.
HPO_SEARCH_MAX <- 100L

# The number in an argument that takes one number. A caller can pass it as
# text, such as "10", which reads as the same number. NA for anything else:
# more than one value, text that is not a number, a logical.
hpo_as_number <- function(x) {
  if (length(x) != 1 || !(is.numeric(x) || is.character(x))) {
    return(NA_real_)
  }
  suppressWarnings(as.numeric(x))
}

# The text for `detail` when a search matched more terms than it returned, or
# NULL. A `totalCount` of 100 is a floor, because JAX stops counting there.
# With fewer than 100 terms read, a higher `limit` reads more of them. The
# sentence on the cap of 100 is for a search that matched 100 or more.
hpo_search_detail <- function(read, total) {
  if (is.na(total)) {
    return(NULL)
  }
  capped <- total >= HPO_SEARCH_MAX
  if (!capped && total <= read) {
    return(NULL)
  }
  paste0(
    "read ",
    read,
    " of ",
    if (capped) "at least " else "",
    total,
    " matching terms.",
    if (!capped) {
      " Raise `limit` to read the rest."
    } else if (read < HPO_SEARCH_MAX) {
      paste0(" Raise `limit`, up to ", HPO_SEARCH_MAX, ", to read more.")
    },
    if (capped) {
      paste0(
        " HPO counts and sends no more than ",
        HPO_SEARCH_MAX,
        " terms for one search, so more than ",
        HPO_SEARCH_MAX,
        " terms can match."
      )
    }
  )
}

#' Turn an HPO gene annotation into a table of diseases
#'
#' Needs no network.
#'
#' Every row is grounded by an OMIM, ORPHA, or DECIPHER id in `id`, and by a
#' MONDO id in `mondo` where HPO has one.
#'
#' @param body A parsed HPO `network/annotation` response.
#'
#' @return A tibble of `id`, `name`, `mondo`, and `description`, one row per
#'   associated disease. `NULL` when there are none.
#'
#' @inherit hpo_search references
#'
#' @examples
#' body <- list(diseases = list(
#'   list(
#'     id = "OMIM:151623",
#'     name = "Li-Fraumeni syndrome",
#'     mondoId = "MONDO:0018875",
#'     description = NULL
#'   )
#' ))
#' hpo_parse_diseases(body)
#'
#' @export
hpo_parse_diseases <- function(body) {
  records <- biohttp::pluck_at(body, "diseases")
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  tibble::tibble(
    id = col_chr(records, "id"),
    name = col_chr(records, "name"),
    mondo = col_chr(records, "mondoId"),
    # HPO sends an explicit null here far more often than it sends prose.
    description = col_chr(records, "description")
  )
}

#' Turn an HPO gene annotation into a table of phenotypes
#'
#' Needs no network.
#'
#' These are the HPO terms observed in the diseases the gene is associated with,
#' not a separate assertion about the gene.
#'
#' @param body A parsed HPO `network/annotation` response.
#'
#' @return A tibble of `id` and `name`, one row per phenotype term. `NULL` when
#'   there are none.
#'
#' @inherit hpo_search references
#'
#' @examples
#' body <- list(phenotypes = list(list(id = "HP:0003002", name = "Breast carcinoma")))
#' hpo_parse_phenotypes(body)
#'
#' @export
hpo_parse_phenotypes <- function(body) {
  records <- biohttp::pluck_at(body, "phenotypes")
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  tibble::tibble(
    id = col_chr(records, "id"),
    name = col_chr(records, "name")
  )
}

#' Turn an HPO search response into a table
#'
#' Needs no network.
#'
#' @param body A parsed HPO `hp/search` response.
#'
#' @return A tibble of `id`, `name`, `definition`, and `descendant_count`, best
#'   match first, which is the order JAX returns. `NULL` when nothing matched.
#'
#' @inherit hpo_search references
#'
#' @examples
#' body <- list(terms = list(list(id = "HP:0001250", name = "Seizure")))
#' hpo_parse_search(body)
#'
#' @export
hpo_parse_search <- function(body) {
  terms <- biohttp::pluck_at(body, "terms")
  if (is.null(terms) || length(terms) == 0) {
    return(NULL)
  }
  tibble::tibble(
    id = col_chr(terms, "id"),
    name = col_chr(terms, "name"),
    definition = col_chr(terms, "definition"),
    # How many terms sit below this one, which is what tells a broad term from
    # a specific one without walking the ontology.
    descendant_count = col_num(terms, "descendantCount")
  )
}

#' Turn an HPO term response into a table
#'
#' Needs no network.
#'
#' @param body A parsed HPO `hp/terms/<id>` response.
#'
#' @return A one-row tibble of `id`, `name`, `definition`, `comment`,
#'   `descendant_count`, and the list columns `synonyms` and `xrefs`. `NULL`
#'   when the body carries no term.
#'
#' @inherit hpo_search references
#'
#' @examples
#' body <- list(id = "HP:0001250", name = "Seizure", synonyms = list("Seizures"))
#' hpo_parse_term(body)
#'
#' @export
hpo_parse_term <- function(body) {
  id <- chr_at(body, "id")
  if (is.na(id)) {
    return(NULL)
  }
  as_chr_list <- function(key) {
    list(as.character(unlist(
      biohttp::pluck_at(body, key, default = list()),
      use.names = FALSE
    )))
  }
  tibble::tibble(
    id = id,
    name = chr_at(body, "name"),
    definition = chr_at(body, "definition"),
    comment = chr_at(body, "comment"),
    descendant_count = num_at(body, "descendantCount"),
    synonyms = as_chr_list("synonyms"),
    xrefs = as_chr_list("xrefs"),
    source_url = paste0(HPO_TERM_WEB, "/", id)
  )
}

#' Search HPO terms by free text
#'
#' HPO gives the number of terms a search matched along with the terms. When
#' that number is above the terms returned, the result stays `ok` and `detail`
#' gives both numbers. HPO stops counting at 100 and sends no more than 100
#' terms for one search, so a broad search such as `"seizure"` reads as "at
#' least 100" and its later matches cannot be read. A narrower search text
#' reaches them.
#'
#' @param query Free text, for example `"seizure"`. One value: more than one
#'   is an error.
#' @param limit Maximum terms to return, 1 or more. HPO sends no more than
#'   100 terms for one search, so a larger `limit` returns up to 100. A number
#'   given as text, such as `"10"`, is read as that number. A value below 1,
#'   or one that is not a single number, is an error.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [hpo_parse_search()].
#'
#' @references
#' Gargano et al. (2024). The Human Phenotype Ontology in 2024: phenotypes
#' around the world. Nucleic Acids Research 52(D1), D1333-D1346.
#' \doi{10.1093/nar/gkad1005}
#'
#' Service documentation: <https://hpo.jax.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(hpo_search("seizure"))
#' }
#'
#' @export
hpo_search <- function(query, limit = 10, ...) {
  check_one_value(query, quote(query), "query", "Call this once per search.")
  limit <- hpo_as_number(limit)
  if (is.na(limit) || limit < 1) {
    stop("limit has to be one number, 1 or more", call. = FALSE)
  }
  if (biohttp::is_blank(query)) {
    return(biohttp::status_no_data(
      source = "HPO",
      detail = "no search text was supplied"
    ))
  }
  res <- biohttp::get_json(
    HPO_URL,
    path = "hp/search",
    query = list(
      q = as.character(query),
      limit = as.integer(min(limit, HPO_SEARCH_MAX))
    ),
    source = "HPO",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- hpo_parse_search(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "HPO",
      http = res$http,
      detail = paste0("HPO matched no term for ", query)
    ))
  }
  biohttp::envelope(
    "ok",
    data = parsed,
    source = "HPO",
    http = res$http,
    detail = hpo_search_detail(
      nrow(parsed),
      as.integer(num_at(res$data, "totalCount"))
    )
  )
}

#' Resolve one HP id to its term
#'
#' @param id An HP id, for example `"HP:0001250"`. One value: more than one is
#'   an error.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the one-row tibble described in
#'   [hpo_parse_term()].
#'
#' @inherit hpo_search references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(hpo_term("HP:0001250"))
#' }
#'
#' @export
hpo_term <- function(id, ...) {
  check_one_value(id, quote(id), "id", "Call this once per term.")
  term <- toupper(trimws(as.character(id %||% "")))
  # The id goes straight into the path, so anything that is not an HP id is
  # refused before a request is made.
  if (length(term) == 0 || !grepl("^HP:[0-9]+$", term)) {
    return(biohttp::status_no_data(
      source = "HPO",
      detail = "an HP term id is required, for example HP:0001250"
    ))
  }
  res <- biohttp::get_json(
    HPO_URL,
    path = paste0("hp/terms/", term),
    source = "HPO",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- hpo_parse_term(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "HPO",
      http = res$http,
      detail = paste0("HPO has no term ", term)
    ))
  }
  biohttp::status_ok(data = parsed, source = "HPO", http = res$http)
}

#' HPO's annotation for a gene
#'
#' @param entrez An NCBI Gene id, for example `7157`. A symbol, an Ensembl id
#'   or an HGNC id finds nothing here, so resolve a symbol first with
#'   [mygene_gene()], which returns `entrez`. One value: more than one is an
#'   error.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a list of two tibbles, `diseases`
#'   and `phenotypes`, either of which may be `NULL`, and `source_url`. The two
#'   tables are kept separate because they are independent arrays in the
#'   response, and joining them would invent a disease-to-phenotype mapping the
#'   response does not carry. See [hpo_parse_diseases()] and
#'   [hpo_parse_phenotypes()].
#'
#' @inherit hpo_search references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(hpo_gene_annotation(7157))$diseases
#' }
#'
#' @export
hpo_gene_annotation <- function(entrez, ...) {
  check_one_value(entrez, quote(entrez), "entrez", "Call this once per gene.")
  id <- trimws(as.character(entrez %||% ""))
  if (length(id) == 0 || !grepl("^[0-9]+$", id)) {
    return(biohttp::status_no_data(
      source = "HPO",
      detail = "an NCBI Gene id is required for an HPO lookup"
    ))
  }
  res <- biohttp::get_json(
    HPO_URL,
    path = paste0("network/annotation/NCBIGene:", id),
    source = "HPO",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  diseases <- hpo_parse_diseases(res$data)
  phenotypes <- hpo_parse_phenotypes(res$data)
  if (is.null(diseases) && is.null(phenotypes)) {
    return(biohttp::status_no_data(
      source = "HPO",
      http = res$http,
      detail = paste0("HPO has no annotation for NCBIGene:", id)
    ))
  }
  biohttp::status_ok(
    data = list(
      diseases = diseases,
      phenotypes = phenotypes,
      source_url = paste0(HPO_WEB, "/NCBIGene:", id)
    ),
    source = "HPO",
    http = res$http
  )
}
