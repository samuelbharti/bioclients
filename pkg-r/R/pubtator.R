# PubTator3: how many articles have a gene tagged as an entity.
#
# Europe PMC matches the raw text, so a symbol count for "MET", "PIGS" or "SET"
# there returns every paper that uses the English word. PubTator3 counts
# articles where its pipeline has tagged the gene as an entity, so an ambiguous
# symbol does not inflate its own count.
#
# A gene PubTator knows and has tagged nowhere is `ok` with a count of 0, as in
# europepmc.R. Only a missing count is a failure. impc.R treats an empty answer
# as `no_data`, because IMPC may never have phenotyped the gene; PubTator has
# searched the whole corpus either way.
#
# PubTator's id for a gene is not always its symbol in upper case. A hyphen
# in the name is an underscore in the id, so HLA-B is @GENE_HLA_B, and
# @GENE_HLA-B counts 0. Some genes go by another name: MT-CO1 is @GENE_COX1.
# So a symbol is first sent to the entity lookup, entity/autocomplete/, which
# lists genes whose name or synonym starts with the text, and the search uses
# the id of the gene whose name is the symbol. The lookup sends at most 100
# entities and answers a larger `limit` with an array holding one message.
# For a text it knows no gene for, it sends an empty array.
#
# The lookup can list two genes that could stand for one symbol: a gene with
# that name, and another gene that has the symbol as a synonym. For GBA1 it
# lists @GENE_GBA first, matched on the synonym GBA1, then @GENE_GBA1,
# matched on the name. The articles of human GBA1 are under @GENE_GBA, 7927
# against 13 on 2026-12-23, because PubTator files the gene under its older
# name. For C7 it lists @GENE_CXCL10 first, matched on the synonym C7, and
# @GENE_C7 thirteenth, and there the gene with the name is the right one:
# 336 articles, with 284 under the Entrez id of human C7. Every entry has
# the same fields, `_id`, `name`, `db_id`, `db`, `biotype`, `description`
# and `match`. `description` is "All Species" on all of them, and `db_id`
# is the NCBI Gene id of one species, which is not always the human one. So
# nothing in the answer shows which of the two cases it is, and the client
# takes the gene with the name in both and names the other gene in `detail`.
# The Entrez id does not have this problem.
#
# An id built from a symbol, such as @GENE_TP53, counts the articles for the
# gene of that name in every species. An id built from an Entrez id, such as
# @GENE_7157, counts those for that one gene, so the count is smaller:
# 286059 against 291462 for TP53 on 2026-12-23.
#
# Endpoint: https://www.ncbi.nlm.nih.gov/research/pubtator3-api

PUBTATOR_URL <- "https://www.ncbi.nlm.nih.gov/research/pubtator3-api"
PUBTATOR_WEB <- "https://www.ncbi.nlm.nih.gov/research/pubtator3"

# The most entities the lookup sends in one answer.
PUBTATOR_LOOKUP_MAX <- 100L

# An Entrez id as text. A whole number of 1 or more is written in full,
# because as.character() writes 100000 as "1e+05". Any other number, such as
# the 0 or -1 a table can use for "no id", is no id and gives "", the same
# as text that is not all digits. Text passes through, trimmed.
pubtator_entrez <- function(entrez) {
  if (is.numeric(entrez) && length(entrez) == 1 && !is.na(entrez)) {
    if (!is.finite(entrez) || entrez < 1 || entrez != round(entrez)) {
      return("")
    }
    return(sprintf("%.0f", entrez))
  }
  trimws(as.character(entrez %||% ""))
}

# The sentence for `detail` when the lookup lists another gene first, matched
# on the symbol as a synonym, and the gene named for the symbol further
# down. `hits` are the entities of the lookup, and `picked` is the place of
# the gene with the name. NULL in any other case: the gene with the name is
# first, or the first gene only starts with the symbol.
#
# `match` reads "Matched on synonyms <m>GBA1</m>" when a synonym matched,
# with the matched text between the tags. Only a synonym that is the whole
# symbol counts, so "<m>C78523</m>" on a lookup for C7 does not.
pubtator_synonym_note <- function(hits, picked, symbol) {
  if (picked == 1L) {
    return(NULL)
  }
  first <- hits[[1]]
  matched <- chr_at(first, "match")[1]
  synonym <- sub("^Matched on synonyms <m>(.*)</m>$", "\\1", matched)
  if (
    is.na(matched) ||
      identical(synonym, matched) ||
      tolower(synonym) != tolower(symbol)
  ) {
    return(NULL)
  }
  paste0(
    "PubTator3 also lists ",
    symbol,
    " as a synonym of ",
    chr_at(first, "name")[1],
    " (",
    chr_at(first, "_id")[1],
    "), and lists that gene first. A count by symbol can miss articles ",
    "filed under that name. The Entrez id is the sure route."
  )
}

# Look a gene symbol up in PubTator's entity list. Returns a list with one of:
# `entity`, the id to search, with `listed` saying whether the lookup named
# the gene and `note`, a sentence for `detail` or NULL, or `envelope`, the
# result to return when the lookup failed or PubTator has no gene of that
# name.
pubtator_lookup <- function(symbol, ...) {
  res <- biohttp::get_json(
    PUBTATOR_URL,
    path = "entity/autocomplete/",
    query = list(query = symbol, concept = "gene", limit = PUBTATOR_LOOKUP_MAX),
    source = "PubTator3",
    ...
  )
  if (!isTRUE(res$ok)) {
    # The lookup answers 200 and an empty array for a text it knows no gene
    # for, so a 404, which biohttp calls no_data, is a failed lookup.
    if (identical(res$status, "no_data")) {
      res <- biohttp::status_error(
        source = "PubTator3",
        http = res$http,
        error = res$error,
        detail = paste0(
          "PubTator3's gene lookup for ",
          symbol,
          " failed: ",
          res$detail %||% res$status
        )
      )
    }
    return(list(envelope = res))
  }
  body <- if (is.list(res$data)) res$data else as.list(res$data)
  hits <- Filter(
    function(hit) {
      is.list(hit) && !biohttp::is_blank(chr_at(hit, "_id")[1])
    },
    body
  )
  if (length(hits) < length(body) || !is.null(names(body))) {
    said <- unlist(body, use.names = FALSE)
    return(list(
      envelope = biohttp::status_error(
        source = "PubTator3",
        http = res$http,
        error = "PubTator3's gene lookup sent an answer the client cannot read.",
        detail = paste0(
          "the gene lookup for ",
          symbol,
          " did not send a list of entities",
          if (is.character(said)) paste0(": ", paste(said, collapse = " "))
        )
      )
    ))
  }
  named <- tolower(col_chr(hits, "name")) %in% tolower(symbol)
  if (any(named)) {
    picked <- which(named)[1]
    return(list(
      entity = chr_at(hits[[picked]], "_id"),
      listed = TRUE,
      note = pubtator_synonym_note(hits, picked, symbol)
    ))
  }
  if (length(hits) < PUBTATOR_LOOKUP_MAX) {
    return(list(envelope = pubtator_no_gene(symbol, res$http)))
  }
  # A full list may have cut the gene off, so the symbol is searched under
  # the id its name would have: upper case, a hyphen written as an underscore.
  list(
    entity = paste0("@GENE_", gsub("-", "_", toupper(symbol), fixed = TRUE)),
    listed = FALSE
  )
}

# The no_data result for a symbol PubTator has no gene for.
pubtator_no_gene <- function(symbol, http) {
  biohttp::status_no_data(
    source = "PubTator3",
    http = http,
    detail = paste0(
      "PubTator3 lists no gene named ",
      symbol,
      ". It can file a gene under another name, as it files MT-CO1 under ",
      "COX1, so give the Entrez id to count by id."
    )
  )
}

#' Build the PubTator3 entity token for a gene
#'
#' Prefers the Entrez id, which names the gene without ambiguity, and falls
#' back to the symbol. Exported because the token is what appears in
#' `source_id`, so a caller reconstructing a citation needs the same rule.
#'
#' Needs no network, so the token for a symbol is the symbol in upper case.
#' That is PubTator's id for most genes and not for all: it writes HLA-B as
#' `@GENE_HLA_B` and files MT-CO1 under `@GENE_COX1`.
#' [pubtator_gene_literature()] looks the id up, and returns the one it
#' searched in `entity`.
#'
#' @param symbol A gene symbol.
#' @param entrez An NCBI Gene id. Used in preference to `symbol` when present.
#'   A number is written in full, so `100000` gives `"@GENE_100000"`. A value
#'   that is no id is ignored and the symbol is used: a number that is not a
#'   whole number of 1 or more, such as `0`, `-1` or `7157.5`, and text that
#'   is not all digits or is `"0"`.
#'
#' @return A single string such as `"@GENE_7157"`, or `NULL` when neither
#'   argument is usable.
#'
#' @inherit pubtator_gene_literature references
#'
#' @examples
#' pubtator_entity("TP53", 7157)
#' pubtator_entity("TP53")
#'
#' @export
pubtator_entity <- function(symbol = NULL, entrez = NULL) {
  id <- pubtator_entrez(entrez)
  # All digits and not all zeros: 0 is no gene's id.
  if (length(id) == 1 && !is.na(id) && grepl("^[0-9]*[1-9][0-9]*$", id)) {
    return(paste0("@GENE_", id))
  }
  cleaned <- clean_symbol(symbol)
  if (is.null(cleaned)) {
    return(NULL)
  }
  paste0("@GENE_", toupper(cleaned))
}

#' Read the article count off a PubTator3 search response
#'
#' Needs no network. `0` is a real count and comes back as `0L`; only an absent
#' `count` is `NA`.
#'
#' @param body A parsed PubTator3 `search/` response.
#'
#' @return A single integer, or `NA_integer_`.
#'
#' @inherit pubtator_gene_literature references
#'
#' @examples
#' pubtator_parse_count(list(count = 4180))
#' pubtator_parse_count(list(count = 0))
#'
#' @export
pubtator_parse_count <- function(body) {
  raw <- biohttp::pluck_at(body, "count", default = NA)
  if (biohttp::is_blank(raw)) {
    return(NA_integer_)
  }
  suppressWarnings(as.integer(raw))
}

#' Turn PubTator3 search results into a table
#'
#' Needs no network.
#'
#' @param body A parsed PubTator3 `search/` response.
#'
#' @return A tibble of `pmid`, `title`, `journal`, `authors` (a list column, as
#'   an article has any number), `year`, and `source_url`. `year` is the
#'   four-digit year as a string, taken from the front of PubTator3's ISO
#'   `date`, and `NA` when the date does not start with one. `NULL` when there
#'   are no results.
#'
#' @inherit pubtator_gene_literature references
#'
#' @examples
#' body <- list(results = list(list(
#'   pmid = 36197410,
#'   title = "TP53 or Not TP53",
#'   journal = "Clin Cancer Res"
#' )))
#' pubtator_parse_results(body)
#'
#' @export
pubtator_parse_results <- function(body) {
  records <- biohttp::pluck_at(body, "results")
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  pmid <- col_chr(records, "pmid")
  # `date` is a full ISO time, for example "2022-12-15T00:00:00Z".
  date <- col_chr(records, "date")
  year <- ifelse(grepl("^[0-9]{4}", date), substr(date, 1L, 4L), NA_character_)
  tibble::tibble(
    pmid = pmid,
    title = col_chr(records, "title"),
    journal = col_chr(records, "journal"),
    authors = lapply(records, function(rec) {
      as.character(unlist(
        biohttp::pluck_at(rec, "authors", default = list()),
        use.names = FALSE
      ))
    }),
    year = year,
    source_url = paste0("https://pubmed.ncbi.nlm.nih.gov/", pmid)
  )
}

#' Articles PubTator3 has tagged with a gene
#'
#' Give the Entrez id when it is known. With an id the call makes one request
#' and counts the articles tagged with that one gene, which is the human gene
#' when the id is a human one.
#'
#' With a symbol alone the call makes two requests. The first asks
#' PubTator's entity lookup for the gene whose name is the symbol, without
#' regard to case, and the second searches the id that gene has. PubTator's
#' id is not always the symbol: HLA-B is `@GENE_HLA_B`. An id found by name
#' covers the gene of that name in every species, so the count for a symbol
#' is larger than the count for the Entrez id of the human gene.
#'
#' When PubTator has no gene of that name the result is `no_data`, and
#' `detail` says so. This happens for an alias, such as MLL for KMT2A, and for
#' a gene PubTator files under another name: MT-CO1 is `@GENE_COX1`. The
#' Entrez id finds these. The lookup lists at most 100 genes that start with
#' the text. When it lists 100 and none has the name, which happens for a
#' symbol of one or two letters, the symbol is searched under the id its name
#' would have, and a count of 0 there is `no_data` too.
#'
#' A count by symbol can be too low when PubTator files the gene under an
#' older name and also holds another gene with the new name. `"GBA1"` is such
#' a symbol: the gene named GBA1 in PubTator's list has about 13 articles,
#' and the articles of human GBA1 are under `@GENE_GBA`, about 7,900. The
#' lookup marks every gene "All Species" and gives no field that says which
#' one is the human gene, so the client takes the gene with the name. The
#' Entrez id is the sure route: `entrez = 2629` counts the human gene.
#'
#' The result says when this can be the case. When the lookup lists another
#' gene first, matched on the symbol as a synonym, the count is still that of
#' the gene with the name, and `detail` names the other gene and its id. The
#' note does not mean the count is wrong: C7 gets one, because CXCL10 has C7
#' as a synonym, and the gene named C7 is the human one.
#'
#' @section Rate limit:
#' No `throttle` is set by default. A call with a symbol alone sends two
#' requests, so a loop over symbols sends two per gene. In a long run, pass
#' a `throttle` through `...` to space the requests out, or give Entrez ids,
#' which take one request each.
#'
#' @param symbol A gene symbol. Used when `entrez` is not given.
#' @param entrez An NCBI Gene id, preferred over `symbol`. `@GENE_7157` names
#'   TP53 by its Entrez id, and no lookup by name is needed.
#'   [mygene_gene()] returns the id. A value that is no id, such as `0`, `-1`
#'   or text that is not all digits, is ignored and the symbol is used.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a list of `count`, `entity`
#'   (the id that was searched), `results` (the tibble from
#'   [pubtator_parse_results()], which may be `NULL`), and `source_url`. A
#'   count of 0 is `ok`, not `no_data`, for an Entrez id and for a symbol
#'   PubTator lists a gene for. `detail` is set on an `ok` result when
#'   PubTator lists the symbol first as a synonym of another gene. `no_data`
#'   when no usable symbol or id was given, or when PubTator has no gene
#'   named for the symbol.
#'
#' @references
#' Wei et al. (2024). PubTator 3.0: an AI-powered literature resource for
#' unlocking biomedical knowledge. Nucleic Acids Research 52(W1), W540-W546.
#' \doi{10.1093/nar/gkae235}
#'
#' Service documentation: <https://www.ncbi.nlm.nih.gov/research/pubtator3/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(pubtator_gene_literature("TP53", 7157))$count
#' }
#'
#' @export
pubtator_gene_literature <- function(symbol = NULL, entrez = NULL, ...) {
  entity <- pubtator_entity(NULL, entrez)
  listed <- TRUE
  cleaned <- NULL
  note <- NULL
  if (is.null(entity)) {
    cleaned <- clean_symbol(symbol)
    if (is.null(cleaned)) {
      return(biohttp::status_no_data(
        source = "PubTator3",
        detail = "no usable gene symbol or Entrez id was supplied"
      ))
    }
    found <- pubtator_lookup(cleaned, ...)
    if (!is.null(found$envelope)) {
      return(found$envelope)
    }
    entity <- found$entity
    listed <- found$listed
    note <- found$note
  }
  res <- biohttp::get_json(
    PUBTATOR_URL,
    # The trailing slash matters: without it NCBI redirects, which costs a round
    # trip on every lookup.
    path = "search/",
    query = list(text = entity),
    source = "PubTator3",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  count <- pubtator_parse_count(res$data)
  if (is.na(count)) {
    return(biohttp::status_no_data(
      source = "PubTator3",
      http = res$http,
      detail = "PubTator3 returned no count"
    ))
  }
  # The lookup did not name the gene, and no article is tagged with the id
  # built from the symbol, so nothing shows that PubTator has this gene.
  if (!listed && count == 0L) {
    return(pubtator_no_gene(cleaned, res$http))
  }
  biohttp::envelope(
    "ok",
    data = list(
      count = count,
      entity = entity,
      results = pubtator_parse_results(res$data),
      source_url = paste0(
        PUBTATOR_WEB,
        "?query=",
        utils::URLencode(entity, reserved = TRUE)
      )
    ),
    source = "PubTator3",
    http = res$http,
    detail = note
  )
}
