# JensenLab DISEASES: disease-to-gene associations with a confidence score.
#
# DISEASES publishes its associations in separate channels. Two are queried here:
# `Knowledge`, which is curated, and `Textmining`, which is mined from the
# literature. Each answers with its own confidence score on a 0 to 5 scale.
#
# The body is a JSON array, and the associations are a map inside `[[1]]`,
# keyed by Ensembl protein id. Element two is `true` when DISEASES has more
# rows than the `limit` that was asked for, and `false` when the map is the
# whole list. Reading the top level as the list of records finds two things,
# neither of them an association, and reports zero genes for every disease
# with no error.
#
# The map can hold the same key more than once. The Knowledge channel sends a
# row per source, so CCND1 under "cancer" (DOID:162) has a MedlinePlus row
# with score 5 and a UniProtKB-KW row with score 4, both under
# ENSP00000227507. `limit` counts these rows, not genes.
#
# The query type codes are positional numbers in the API: `type1 = -26` means
# the id is a Disease Ontology term, and `type2 = 9606` means human genes only.
# They are named constants below.
#
# Endpoint: https://api.jensenlab.org

DISEASES_URL <- "https://api.jensenlab.org"
DISEASES_WEB <- "https://diseases.jensenlab.org"

# The curated channel and the text-mined channel. Each result row names its
# channel, so a caller can tell where a score came from.
DISEASES_CHANNELS <- c("Knowledge", "Textmining")

# -26 selects a Disease Ontology term, 9606 selects human.
DISEASES_DISEASE_TYPE <- -26L
DISEASES_HUMAN_TAXON <- 9606L

#' Turn one DISEASES channel response into a table
#'
#' Needs no network.
#'
#' @param body A parsed response from one DISEASES channel.
#' @param channel The channel the body came from, recorded in the result.
#'
#' @return A tibble of `symbol`, `protein`, `score`, `channel`, and `sources`,
#'   one row per associated gene. `NULL` when the channel has no associations.
#'   Rows with no symbol or a non-finite score are dropped, because neither is
#'   usable.
#'
#'   The `Knowledge` channel sends a row for each source that supports a gene,
#'   and a source can send several. These rows are folded into one: `score` is
#'   the highest of them, and `sources` names each source once, separated by
#'   `", "`, for example `"MedlinePlus, UniProtKB-KW"`. `sources` is `NA` for
#'   the `Textmining` channel, which names no source.
#'
#' @inherit diseases_channel references
#'
#' @examples
#' body <- list(
#'   list(
#'     ENSP00000351015 = list(name = "NF1", score = 5, source = "MedlinePlus")
#'   ),
#'   FALSE
#' )
#' diseases_parse_channel(body, "Knowledge")
#'
#' @export
diseases_parse_channel <- function(body, channel = NA_character_) {
  # The associations sit in the first element of the array.
  entries <- if (is.list(body) && length(body) >= 1) body[[1]] else NULL
  if (is.null(entries) || length(entries) == 0) {
    return(NULL)
  }
  symbol <- col_chr(entries, "name")
  # A score that is not a number is dropped by the is.finite() check below. The
  # coercion warning that gets there first names neither the field nor the
  # service, so it is noise on a row that is already being discarded.
  score <- suppressWarnings(col_num(entries, "score"))
  keep <- !is.na(symbol) & nzchar(symbol) & is.finite(score)
  if (!any(keep)) {
    return(NULL)
  }
  # The map is keyed by Ensembl protein id, which is the only grounding the
  # response carries for a row. vapply over a named list keeps those names on
  # every column, so they are stripped here once.
  protein <- names(entries) %||% rep(NA_character_, length(entries))
  symbol <- unname(symbol[keep])
  protein <- unname(protein[keep])
  score <- unname(score[keep])
  source <- unname(col_chr(entries, "source")[keep])

  # The map repeats a protein key, once per source row. The rows of a protein
  # become one row, placed where its first row was. The scores come highest
  # first, so the rows stay in that order.
  key <- paste(protein, symbol)
  groups <- split(seq_along(key), factor(key, levels = unique(key)))
  best <- vapply(
    groups,
    function(idx) idx[[which.max(score[idx])]],
    integer(1),
    USE.NAMES = FALSE
  )
  sources <- vapply(
    groups,
    function(idx) {
      named <- unique(source[idx])
      named <- named[!is.na(named) & nzchar(named)]
      if (length(named) == 0) NA_character_ else paste(named, collapse = ", ")
    },
    character(1),
    USE.NAMES = FALSE
  )
  tibble::tibble(
    symbol = symbol[best],
    protein = protein[best],
    score = score[best],
    channel = channel,
    sources = sources
  )
}

# TRUE when DISEASES says it has more rows than the `limit` that was asked
# for. The flag is the second element of the body.
diseases_has_more <- function(body) {
  is.list(body) && length(body) >= 2 && isTRUE(body[[2]])
}

# The `detail` of a result whose channels were cut at the limit.
diseases_cut_note <- function(channels, limit) {
  paste0(
    "The ",
    paste(channels, collapse = " and "),
    if (length(channels) > 1) " lists were" else " list was",
    " cut at the limit of ",
    limit,
    " rows, and DISEASES has more. Raise `limit` to read them."
  )
}

# Bring a Disease Ontology id into the form DISEASES matches, or NULL for a
# blank one. DISEASES compares the id as written: "doid:162" and "DOID:162 "
# both find nothing, with no error. So the spaces around the id go and the
# prefix is written in upper case. More than one id is an argument error.
diseases_clean_id <- function(doid) {
  check_one_value(
    doid,
    quote(doid),
    "doid",
    "Call this once per disease."
  )
  if (biohttp::is_blank(doid)) {
    return(NULL)
  }
  id <- trimws(as.character(doid))
  if (!nzchar(id)) {
    return(NULL)
  }
  sub("^([A-Za-z]+):", "\\U\\1:", id, perl = TRUE)
}

#' Combine DISEASES channels, keeping the strongest score per gene
#'
#' Needs no network.
#'
#' @section The combined score:
#' DISEASES scores each channel separately and does not publish a combined
#' figure. Taking the maximum treats curated and mined evidence as
#' interchangeable, which suits a screen that looks for any support at all. To
#' know where the support came from, use [diseases_channel()] and keep the
#' channels separate.
#'
#' @param tables A list of tibbles from [diseases_parse_channel()]. `NULL`
#'   entries are ignored.
#'
#' @return A tibble of `symbol`, `score`, and `channel`, ordered by score,
#'   highest first. `channel` names the channel the winning score came from.
#'   `NULL` when there is nothing to combine.
#'
#' @inherit diseases_channel references
#'
#' @examples
#' diseases_merge_channels(list(
#'   tibble::tibble(symbol = "NF1", protein = NA, score = 5, channel = "Knowledge"),
#'   tibble::tibble(symbol = "NF1", protein = NA, score = 2, channel = "Textmining")
#' ))
#'
#' @export
diseases_merge_channels <- function(tables) {
  tables <- Filter(function(x) !is.null(x) && nrow(x) > 0, tables)
  if (length(tables) == 0) {
    return(NULL)
  }
  symbol <- unlist(lapply(tables, function(x) x$symbol), use.names = FALSE)
  score <- unlist(lapply(tables, function(x) x$score), use.names = FALSE)
  channel <- unlist(lapply(tables, function(x) x$channel), use.names = FALSE)
  best <- vapply(
    split(seq_along(symbol), symbol),
    function(idx) {
      idx[[which.max(score[idx])]]
    },
    integer(1)
  )
  ord <- order(-score[best])
  tibble::tibble(
    symbol = unname(symbol[best][ord]),
    score = unname(score[best][ord]),
    channel = unname(channel[best][ord])
  )
}

#' Genes DISEASES associates with a disease, from one channel
#'
#' @section A list cut at the limit:
#' DISEASES sends at most `limit` rows and says whether it has more. When it
#' has, the result is still `ok`, and `detail` says that the list was cut and
#' that a higher `limit` reads the rest. The rows come highest score first, so
#' the ones left out score no higher than the ones returned. With the default
#' of 300, the `Knowledge` list for cancer, `"DOID:162"`, is cut.
#'
#' @param doid One Disease Ontology id, for example `"DOID:0060293"`. Spaces
#'   around it are dropped and the prefix is written in upper case, so
#'   `"doid:0060293"` works. More than one id is an error.
#' @param channel `"Knowledge"` for curated associations or `"Textmining"` for
#'   mined ones.
#' @param limit Maximum rows to ask for. The `Knowledge` channel has a row for
#'   each source behind a gene, so the genes returned can be fewer than the
#'   rows.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [diseases_parse_channel()]. `detail` is set when the list was cut at
#'   `limit`.
#'
#' @references
#' Pletscher-Frankild et al. (2015). DISEASES: text mining and data
#' integration of disease-gene associations. Methods 74, 83-89.
#' \doi{10.1016/j.ymeth.2014.11.020}
#'
#' Service documentation: <https://diseases.jensenlab.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(diseases_channel("DOID:0060293", "Knowledge"))
#' }
#'
#' @export
diseases_channel <- function(
  doid,
  channel = c("Knowledge", "Textmining"),
  limit = 300,
  ...
) {
  channel <- match.arg(channel)
  doid <- diseases_clean_id(doid)
  if (is.null(doid)) {
    return(biohttp::status_no_data(
      source = "DISEASES",
      detail = "a Disease Ontology id is required for a DISEASES lookup"
    ))
  }
  res <- biohttp::get_json(
    DISEASES_URL,
    path = channel,
    query = diseases_query(doid, limit),
    source = "DISEASES",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- diseases_parse_channel(res$data, channel)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "DISEASES",
      http = res$http,
      detail = paste0("DISEASES has no ", channel, " genes for ", doid)
    ))
  }
  biohttp::envelope(
    "ok",
    data = parsed,
    source = "DISEASES",
    http = res$http,
    detail = if (diseases_has_more(res$data)) {
      diseases_cut_note(channel, limit)
    }
  )
}

diseases_query <- function(doid, limit) {
  list(
    type1 = DISEASES_DISEASE_TYPE,
    id1 = as.character(doid),
    type2 = DISEASES_HUMAN_TAXON,
    limit = limit,
    format = "json"
  )
}

#' Genes DISEASES associates with a disease, across both channels
#'
#' Queries `Knowledge` and `Textmining` together and keeps the strongest score
#' per gene. Read the note on [diseases_merge_channels()] before relying on the
#' combined score.
#'
#' @inheritParams diseases_channel
#'
#' @section A failed channel fails the call:
#' If either channel errors, the call returns that channel's envelope. A score
#' built from the other channel alone would look like a weaker association, and
#' the envelope has no status for a partial answer. Call [diseases_channel()]
#' once per channel to handle each one on its own.
#'
#' @section A list cut at the limit:
#' `limit` applies to each channel. When DISEASES has more rows than that for
#' a channel, the result is still `ok`, and `detail` names the channel that
#' was cut and says that a higher `limit` reads the rest. A gene left out of a
#' cut channel is scored from the other channel alone, or is missing.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [diseases_merge_channels()], with `source_url` added. `detail` is set
#'   when a channel was cut at `limit`.
#'
#' @inherit diseases_channel references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(diseases_gene_associations("DOID:0060293"))
#' }
#'
#' @export
diseases_gene_associations <- function(doid, limit = 300, ...) {
  doid <- diseases_clean_id(doid)
  if (is.null(doid)) {
    return(biohttp::status_no_data(
      source = "DISEASES",
      detail = "a Disease Ontology id is required for a DISEASES lookup"
    ))
  }
  results <- biohttp::get_json_many(
    DISEASES_URL,
    path = as.list(DISEASES_CHANNELS),
    queries = rep(list(diseases_query(doid, limit)), length(DISEASES_CHANNELS)),
    source = "DISEASES",
    ...
  )
  failed <- Filter(function(r) !isTRUE(r$ok), results)
  if (length(failed) > 0) {
    return(failed[[1]])
  }
  tables <- lapply(seq_along(results), function(i) {
    diseases_parse_channel(results[[i]]$data, DISEASES_CHANNELS[[i]])
  })
  merged <- diseases_merge_channels(tables)
  http <- results[[1]]$http
  if (is.null(merged)) {
    return(biohttp::status_no_data(
      source = "DISEASES",
      http = http,
      detail = paste0("DISEASES has no genes for ", doid)
    ))
  }
  merged$source_url <- paste0(
    DISEASES_WEB,
    "/Entity?type1=",
    DISEASES_DISEASE_TYPE,
    "&type2=",
    DISEASES_HUMAN_TAXON,
    "&id1=",
    utils::URLencode(as.character(doid), reserved = TRUE)
  )
  cut <- vapply(results, function(r) diseases_has_more(r$data), logical(1))
  biohttp::envelope(
    "ok",
    data = merged,
    source = "DISEASES",
    http = http,
    detail = if (any(cut)) diseases_cut_note(DISEASES_CHANNELS[cut], limit)
  )
}
