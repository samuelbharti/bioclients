# Pharos / IDG: Target Development Level.
#
# TDL is IDG's tractability classification, ordered Tclin > Tchem > Tbio > Tdark.
# It is a druggability signal for prioritization, never a clinical call. The
# client reports the TDL Pharos assigned, as a category.
#
# Endpoint: https://pharos-api.ncats.io/graphql

PHAROS_URL <- "https://pharos-api.ncats.io/graphql"
PHAROS_WEB <- "https://pharos.nih.gov/targets"

# The known TDL values, best-characterized first. The parser checks each
# returned TDL against this list.
PHAROS_TDL_LEVELS <- c("Tclin", "Tchem", "Tbio", "Tdark")

# The query takes an array of symbols, like DGIdb's.
#
# The inner `targets` list holds Pharos's first 10 targets unless `top` asks
# for more, and drops the rest with no sign. `count` is how many there are in
# all, so a short list can be seen and asked for again.
PHAROS_QUERY <- paste(
  "query($syms: [String!], $top: Int) {",
  "  targets(targets: $syms) { count targets(top: $top) { sym tdl } }",
  "}",
  sep = "\n"
)

# One POST of the targets query, asking for up to `top` targets.
pharos_post <- function(symbols, top, ...) {
  biohttp::post_json(
    PHAROS_URL,
    body = list(
      query = PHAROS_QUERY,
      variables = list(syms = as.list(symbols), top = as.integer(top))
    ),
    source = "Pharos",
    ...
  )
}

#' Turn a Pharos targets response into a table
#'
#' Needs no network. Rows come back in `symbols` order, one per input.
#'
#' A TDL outside the four known levels is reported as `NA`, so a caller never
#' has to guess whether an unexpected string is a new level or a typo.
#'
#' @section A symbol with several targets:
#' A Pharos target is a protein, and one symbol can name several. HLA-A names
#' 21, one per allele protein, at three different levels. `tdl` is the
#' highest level over the symbol's targets, in the order Tclin, Tchem, Tbio,
#' Tdark, and `n_targets` is how many targets there are.
#'
#' @param body A parsed Pharos GraphQL response body.
#' @param symbols The gene symbols that were queried, in the order asked.
#'
#' @return A tibble of `symbol`, `tdl`, `source_url`, and `n_targets`, one row
#'   per entry in `symbols`. `tdl` is one of `Tclin`, `Tchem`, `Tbio`, `Tdark`,
#'   or `NA`. `n_targets` is the number of Pharos targets the symbol names,
#'   `0` for a symbol Pharos does not return.
#'
#' @inherit pharos_targets references
#'
#' @examples
#' body <- list(data = list(targets = list(targets = list(
#'   list(sym = "NF1", tdl = "Tbio")
#' ))))
#' pharos_parse_targets(body, "NF1")
#'
#' @export
pharos_parse_targets <- function(body, symbols) {
  targets <- biohttp::pluck_at(body, "data", "targets", "targets")
  wanted <- toupper(trimws(as.character(symbols)))
  if (is.null(targets)) {
    found <- character()
    levels <- character()
  } else {
    found <- toupper(col_chr(targets, "sym"))
    levels <- col_chr(targets, "tdl")
  }

  rows <- lapply(seq_along(wanted), function(i) {
    at <- which(found == wanted[i])
    # The highest level over the symbol's targets. An unrecognized level
    # matches nothing in the list, so it is skipped, and a symbol with no
    # recognized level is NA. Passing an unknown string through would let a
    # caller branch on something this package has never seen.
    rank <- match(levels[at], PHAROS_TDL_LEVELS)
    tdl <- if (all(is.na(rank))) {
      NA_character_
    } else {
      PHAROS_TDL_LEVELS[min(rank, na.rm = TRUE)]
    }
    tibble::tibble(
      symbol = wanted[i],
      tdl = tdl,
      source_url = if (length(at) == 0) {
        NA_character_
      } else {
        paste0(PHAROS_WEB, "/", wanted[i])
      },
      n_targets = length(at)
    )
  })
  do.call(rbind, rows)
}

#' Target Development Level for many genes
#'
#' One request for the whole list, because Pharos's `targets` query already takes
#' an array.
#'
#' Pharos sends 10 targets unless asked for more, and one symbol can name more
#' than one target (CDKN2A names two). So the request asks for twice as many
#' targets as symbols. When Pharos reports more targets than that, a second
#' request asks for all of them, so no symbol is left `NA` because the list was
#' cut short.
#'
#' A symbol that names several targets gets the highest level among them, and
#' `n_targets` gives the count.
#'
#' @param symbols Gene symbols.
#' @param ... Passed to [biohttp::post_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per entry in
#'   `symbols`, in the same order. See [pharos_parse_targets()].
#'
#' @references
#' Kelleher et al. (2023). Pharos 2023: an integrated resource for the
#' understudied human proteome. Nucleic Acids Research 51(D1), D1405-D1416.
#' \doi{10.1093/nar/gkac1033}
#'
#' Service documentation: <https://pharos.nih.gov/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(pharos_targets(c("NF1", "EGFR")))
#' }
#'
#' @export
pharos_targets <- function(symbols, ...) {
  cleaned <- vapply(
    symbols,
    function(symbol) clean_symbol(symbol) %||% NA_character_,
    character(1),
    USE.NAMES = FALSE
  )
  usable <- toupper(cleaned[!is.na(cleaned)])
  if (length(usable) == 0) {
    return(biohttp::status_no_data(
      source = "Pharos",
      detail = "no usable gene symbols were supplied"
    ))
  }
  top <- 2L * length(usable)
  res <- pharos_post(usable, top, ...)
  bad <- biohttp::graphql_error(res, "Pharos")
  if (!is.null(bad)) {
    return(bad)
  }
  count <- num_at(biohttp::pluck_at(res$data, "data", "targets"), "count")
  if (!is.na(count) && count > top) {
    res <- pharos_post(usable, count, ...)
    bad <- biohttp::graphql_error(res, "Pharos")
    if (!is.null(bad)) {
      return(bad)
    }
  }
  biohttp::status_ok(
    data = pharos_parse_targets(res$data, toupper(cleaned)),
    source = "Pharos",
    http = res$http
  )
}

#' Target Development Level for one gene
#'
#' Calls [pharos_targets()] with one symbol.
#'
#' @param symbol A gene symbol.
#' @inheritParams pharos_targets
#'
#' @return A biohttp envelope whose `data` is a one-row tibble.
#'
#' @inherit pharos_targets references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(pharos_target("NF1"))
#' }
#'
#' @export
pharos_target <- function(symbol, ...) {
  pharos_targets(symbol, ...)
}
