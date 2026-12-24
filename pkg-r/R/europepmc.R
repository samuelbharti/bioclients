# Europe PMC: literature search and hit counts.
#
# [europepmc_count()] returns `ok` with a count of 0 when a query matches
# nothing; its help page gives the reason. impc.R does the opposite, because an
# IMPC zero cannot be told from "never tested".
#
# Without `sort` the results come in order of relevance. `sort=P_PDATE_D desc`
# orders them by print publication date, newest first, and `pubYear` then
# never rises from one row to the next. A print date can be ahead of today,
# since an article is online before its issue is printed, so the first rows
# of that order are articles dated in the future. The two orders give
# different pages: on 2026-12-23, 2 of the first 25 rows for "BRAF" AND
# "V600E" were in both.
#
# Europe PMC sends some errors with HTTP 200 and a body of `errCode` and
# `errMsg` alone. A `pageSize` of 0 or above 1000 gets
# {"errCode":404,"errMsg":"Invalid page size provided. Valid size is between
# 1 and 1000"}, and a `sort` it cannot read gets errCode 503.
#
# A title can hold markup. Most come with the tags escaped, as
# "&lt;i&gt;BRAF&lt;/i&gt;" and "H&amp;E", and some preprints with the tags
# as they are, "<sup>V600E</sup>". A superscript can carry meaning that the
# text loses with the tag: "10<sup>7</sup> cells" and "10<sup>-6</sup> M".
#
# Endpoint: https://www.ebi.ac.uk/europepmc/webservices/rest

EUROPEPMC_URL <- "https://www.ebi.ac.uk/europepmc/webservices/rest"
EUROPEPMC_WEB <- "https://europepmc.org"

# The largest page Europe PMC sends.
EUROPEPMC_PAGE_MAX <- 1000L

# The `sort` value that orders by print publication date, newest first.
EUROPEPMC_BY_DATE <- "P_PDATE_D desc"

# An inline tag in a title, with or without attributes. Only these tag names
# count, and an attribute has to be written name="value", so the "<" and ">"
# of "a<b and b>c" stay as text.
EUROPEPMC_TAG <- paste0(
  "</?(i|b|u|em|strong|sup|sub|sc|small|span|tt|br|italic|bold)",
  "(\\s+[a-z:-]+\\s*=\\s*(\"[^\"]*\"|'[^']*'))*\\s*/?>"
)

# A power of ten: a superscript that holds a whole number, with or without a
# sign, right after the number 10, as in "10<sup>7</sup>" or
# "4 x 10<sup>-6</sup>". The sign can be "-", "+" or the minus sign U+2212.
# The 10 has to stand on its own. It cannot end a longer number, such as 110
# or 2.10, or follow a letter other than the "x" of "5x10". A superscript
# after any other digit is left to the tag rule, since "H2<sup>18</sup>O" is
# an isotope and the 1 of "2020<sup>1</sup>" is a footnote mark. A Perl
# pattern.
EUROPEPMC_POWER_OF_TEN <- paste0(
  "(?<![0-9A-WYZa-wyz])(?<![0-9][.,])10",
  "<sup>\\s*([-+\u2212]?[0-9]+)\\s*</sup>"
)

# The code points of the Greek letters, under their HTML entity names:
# capitals from U+0391, with no letter at U+03A2, then small letters from
# U+03B1, where "sigmaf" is the final sigma.
EUROPEPMC_GREEK <- c(0x391:0x3A1, 0x3A3:0x3A9, 0x3B1:0x3C9)
names(EUROPEPMC_GREEK) <- c(
  c("Alpha", "Beta", "Gamma", "Delta", "Epsilon", "Zeta", "Eta", "Theta"),
  c("Iota", "Kappa", "Lambda", "Mu", "Nu", "Xi", "Omicron", "Pi", "Rho"),
  c("Sigma", "Tau", "Upsilon", "Phi", "Chi", "Psi", "Omega"),
  c("alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta"),
  c("iota", "kappa", "lambda", "mu", "nu", "xi", "omicron", "pi", "rho"),
  c("sigmaf", "sigma", "tau", "upsilon", "phi", "chi", "psi", "omega")
)

# The code points of the named HTML entities a title is likely to hold. The
# names are matched with case, as HTML does: "&Alpha;" and "&alpha;" are two
# letters.
EUROPEPMC_ENTITIES <- c(
  c(amp = 0x26, lt = 0x3C, gt = 0x3E, quot = 0x22, apos = 0x27),
  c(nbsp = 0xA0, deg = 0xB0, plusmn = 0xB1, micro = 0xB5, times = 0xD7),
  c(lsquo = 0x2018, rsquo = 0x2019, ldquo = 0x201C, rdquo = 0x201D),
  c(ndash = 0x2013, mdash = 0x2014, hellip = 0x2026),
  EUROPEPMC_GREEK
)

# The character each HTML entity in `codes` stands for. A numeric entity is
# decimal, such as "&#39;", or hexadecimal, such as "&#x3b1;". A named one is
# looked up in EUROPEPMC_ENTITIES. An entity with an unknown name, or with a
# number that is no character, comes back as it is.
europepmc_entity_chars <- function(codes) {
  inner <- substr(codes, 2L, nchar(codes) - 1L)
  by_number <- startsWith(inner, "#")
  hex <- grepl("^#[xX]", inner)
  decimal <- by_number & !hex
  point <- rep(NA_integer_, length(codes))
  point[hex] <- strtoi(substring(inner[hex], 3L), 16L)
  point[decimal] <- strtoi(substring(inner[decimal], 2L), 10L)
  point[!by_number] <- as.integer(EUROPEPMC_ENTITIES[inner[!by_number]])
  valid <- !is.na(point) &
    point > 0L &
    point <= 0x10FFFFL &
    !(point >= 0xD800L & point <= 0xDFFFL)
  codes[valid] <- vapply(point[valid], intToUtf8, character(1))
  codes
}

# Turn a title into plain text. HTML entities become their characters, in
# one pass, so "&amp;lt;" ends as the text "&lt;". A power of ten is written
# with a caret, so "10<sup>7</sup>" is "10^7" and not "107". Then inline tags
# such as <i> and <sup> are removed. Vectorised, NA stays NA.
europepmc_plain_title <- function(title) {
  known <- !is.na(title)
  text <- title[known]
  found <- gregexpr(
    "&(#[0-9]{1,7}|#[xX][0-9a-fA-F]{1,6}|[A-Za-z][A-Za-z0-9]{1,9});",
    text
  )
  regmatches(text, found) <- lapply(
    regmatches(text, found),
    europepmc_entity_chars
  )
  text <- gsub(
    EUROPEPMC_POWER_OF_TEN,
    "10^\\1",
    text,
    perl = TRUE,
    ignore.case = TRUE
  )
  text <- gsub(EUROPEPMC_TAG, "", text, perl = TRUE, ignore.case = TRUE)
  title[known] <- text
  title
}

# The page size for a `limit`: a whole number from 1 to EUROPEPMC_PAGE_MAX,
# as an integer. One number is taken, or one string that reads as a number,
# such as "15". Anything else is an argument error, because Europe PMC
# answers a page size outside the range with HTTP 200 and an error body.
europepmc_page_size <- function(limit) {
  size <- limit
  if (is.character(size) && length(size) == 1 && !is.na(size)) {
    size <- suppressWarnings(as.numeric(trimws(size)))
  }
  if (
    !is.numeric(size) ||
      length(size) != 1 ||
      is.na(size) ||
      size < 1 ||
      size > EUROPEPMC_PAGE_MAX ||
      size != round(size)
  ) {
    stop(
      "`limit` has to be a whole number from 1 to ",
      EUROPEPMC_PAGE_MAX,
      ", the largest page Europe PMC sends",
      call. = FALSE
    )
  }
  as.integer(size)
}

# The error envelope for a body that carries `errCode` or `errMsg`, or NULL
# for any other body. Europe PMC sends such a body with HTTP 200.
europepmc_body_error <- function(res) {
  if (!is.list(res$data)) {
    return(NULL)
  }
  code <- biohttp::pluck_at(res$data, "errCode")
  message <- biohttp::pluck_at(res$data, "errMsg")
  if (is.null(code) && is.null(message)) {
    return(NULL)
  }
  biohttp::status_error(
    source = "Europe PMC",
    http = res$http,
    error = "Europe PMC answered with an error message.",
    detail = paste0(
      "Europe PMC answered with error ",
      as.character(code %||% "of no code")[[1]],
      ": ",
      as.character(message %||% "no message")[[1]]
    )
  )
}

#' Build a Europe PMC query from terms
#'
#' Each term is quoted so a multi-word term matches as a phrase instead of as
#' loose words, and the terms are ANDed. Quoting also stops a term containing a
#' space or a colon from being read as query syntax.
#'
#' @param ... Terms, for example a gene symbol and an rsID. Blank terms are
#'   dropped.
#'
#' @return A single query string, or `NULL` when nothing usable was given.
#'
#' @inherit europepmc_search references
#'
#' @examples
#' europepmc_query("BRAF")
#' europepmc_query("BRAF", "V600E")
#'
#' @export
europepmc_query <- function(...) {
  terms <- trimws(as.character(c(...)))
  terms <- terms[!is.na(terms) & nzchar(terms)]
  if (length(terms) == 0) {
    return(NULL)
  }
  # A quote inside a term would close the phrase early and change the query.
  terms <- gsub("\"", "", terms, fixed = TRUE)
  paste(paste0("\"", terms, "\""), collapse = " AND ")
}

#' Turn Europe PMC search results into a table
#'
#' Needs no network.
#'
#' `source_id` is the citable identifier: `PMID:<n>` where there is a PMID, and
#' `<source>:<id>` otherwise, because a preprint or a patent record has no PMID
#' but is still groundable.
#'
#' `title` is plain text. Europe PMC sends the markup of a title escaped, as
#' `&lt;i&gt;BRAF&lt;/i&gt;` and `H&amp;E`, so HTML entities are turned into
#' their characters and inline tags such as `<i>`, `<sup>` and `<sub>` are
#' removed. Numeric entities are decoded, and so are the common named ones:
#' the quotes and dashes, `&nbsp;`, `&hellip;`, `&deg;`, `&plusmn;`,
#' `&times;`, `&micro;` and the Greek letters. An entity with any other name
#' stays as text. A power of ten is written with a caret, so
#' `10<sup>7</sup>` reads `10^7` and `4 x 10<sup>-6</sup>` reads `4 x 10^-6`.
#' This applies only to a superscript whole number right after the number 10.
#' Any other superscript or subscript loses its tag only: `Ca2+`, `CD4+`,
#' `H2O`, `IC50`, and `H2<sup>18</sup>O` reads `H218O`.
#'
#' @param body A parsed Europe PMC `search` response, with the records in
#'   `resultList$result`. A bare list of records, with no names, is read as
#'   the records.
#'
#' @return A tibble of `title`, `authors`, `year`, `journal`, `pmid`, `doi`,
#'   `cited_by`, `source`, `source_id`, and `source_url`, in the order Europe
#'   PMC sent the records. `NULL` when nothing matched, or when a named body
#'   has no result list.
#'
#' @inherit europepmc_search references
#'
#' @examples
#' body <- list(resultList = list(result = list(list(
#'   id = "36197410",
#'   source = "MED",
#'   pmid = "36197410",
#'   title = "TP53 or Not TP53",
#'   authorString = "Green SD.",
#'   journalTitle = "Clin Cancer Res",
#'   pubYear = "2022"
#' ))))
#' europepmc_parse_results(body)
#'
#' @export
europepmc_parse_results <- function(body) {
  records <- biohttp::pluck_at(body, "resultList", "result")
  # A list with no names is the records themselves. A named body without a
  # result list, such as the error body, holds no records.
  if (is.null(records) && is.list(body) && is.null(names(body))) {
    records <- body
  }
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  pmid <- col_chr(records, "pmid")
  source <- col_chr(records, "source")
  id <- col_chr(records, "id")
  tibble::tibble(
    title = europepmc_plain_title(col_chr(records, "title")),
    authors = col_chr(records, "authorString"),
    year = col_chr(records, "pubYear"),
    journal = col_chr(records, "journalTitle"),
    pmid = pmid,
    doi = col_chr(records, "doi"),
    cited_by = col_num(records, "citedByCount"),
    source = source,
    source_id = ifelse(
      !is.na(pmid) & nzchar(pmid),
      paste0("PMID:", pmid),
      paste0(source, ":", id)
    ),
    source_url = paste0(EUROPEPMC_WEB, "/article/", source, "/", id)
  )
}

#' Read the hit count off a Europe PMC response
#'
#' Needs no network. `0` is a real count and comes back as `0L`; only an absent
#' `hitCount` is `NA`.
#'
#' @param body A parsed Europe PMC `search` response.
#'
#' @return A single integer, or `NA_integer_`.
#'
#' @inherit europepmc_search references
#'
#' @examples
#' europepmc_parse_count(list(hitCount = 2530))
#' europepmc_parse_count(list(hitCount = 0))
#'
#' @export
europepmc_parse_count <- function(body) {
  raw <- biohttp::pluck_at(body, "hitCount", default = NA)
  if (biohttp::is_blank(raw)) {
    return(NA_integer_)
  }
  suppressWarnings(as.integer(raw))
}

#' Search Europe PMC
#'
#' The results come in Europe PMC's relevance order, its default, unless
#' `sort = "date"`. The two orders return different rows for a query with
#' more matches than `limit`.
#'
#' @param query A query string. Build one with [europepmc_query()] to get the
#'   quoting right. One value: more than one is an error.
#' @param limit Maximum results to return, a whole number from 1 to 1000, the
#'   largest page Europe PMC sends. It can be a number or text that reads as
#'   one, such as `"15"`. Any other value is an error.
#' @param sort `"relevance"`, the default, sends no sort, and Europe PMC
#'   lists the best matches first. `"date"` sends `P_PDATE_D desc`: the
#'   newest print publication date first, so `year` never rises from one row
#'   to the next. A print date can be ahead of today, because an article is
#'   online before its issue is printed, so the first rows of `"date"` can be
#'   articles dated in the future.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a list of `results` (the tibble
#'   from [europepmc_parse_results()], in the order `sort` names), `count`
#'   (Europe PMC's total, not the page size), and `query`. `no_data` when
#'   nothing matched.
#'   An `error` when Europe PMC answers with an error message in the body,
#'   which it can send with HTTP 200.
#'
#' @references
#' Ferguson et al. (2021). Europe PMC in 2020. Nucleic Acids Research
#' 49(D1), D1507-D1514. \doi{10.1093/nar/gkaa994}
#'
#' Service documentation: <https://europepmc.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(europepmc_search(europepmc_query("BRAF", "V600E")))
#' }
#'
#' @export
europepmc_search <- function(
  query,
  limit = 15,
  sort = c("relevance", "date"),
  ...
) {
  check_one_value(query, quote(query), "query", "Call this once per query.")
  sort <- match.arg(sort)
  limit <- europepmc_page_size(limit)
  if (biohttp::is_blank(query)) {
    return(biohttp::status_no_data(
      source = "Europe PMC",
      detail = "no literature query was supplied"
    ))
  }
  res <- biohttp::get_json(
    EUROPEPMC_URL,
    path = "search",
    query = c(
      list(
        query = as.character(query),
        format = "json",
        resultType = "lite",
        pageSize = limit
      ),
      # Relevance is Europe PMC's own order, so that request has no `sort`.
      if (sort == "date") list(sort = EUROPEPMC_BY_DATE)
    ),
    source = "Europe PMC",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  failed <- europepmc_body_error(res)
  if (!is.null(failed)) {
    return(failed)
  }
  parsed <- europepmc_parse_results(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "Europe PMC",
      http = res$http,
      detail = paste0("Europe PMC found no publications for ", query)
    ))
  }
  biohttp::status_ok(
    data = list(
      results = parsed,
      count = europepmc_parse_count(res$data),
      query = as.character(query)
    ),
    source = "Europe PMC",
    http = res$http
  )
}

#' How many publications Europe PMC has for a query
#'
#' Asks for one row with `resultType = "idlist"`, because only the count is
#' wanted.
#'
#' A count of 0 comes back as `ok`, not as `no_data`. It means Europe PMC has
#' no papers for the query, which is a real measurement, and `no_data` would
#' make a gene with no literature look the same as an outage.
#' [europepmc_search()] does return `no_data` for an empty result list, because
#' there are no rows to hand back.
#'
#' @inheritParams europepmc_search
#'
#' @return A biohttp envelope whose `data` is a list of `count`, `query`, and
#'   `source_url`. An `error` when Europe PMC answers with an error message in
#'   the body, which it can send with HTTP 200.
#'
#' @inherit europepmc_search references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(europepmc_count(europepmc_query("NF1")))$count
#' }
#'
#' @export
europepmc_count <- function(query, ...) {
  check_one_value(query, quote(query), "query", "Call this once per query.")
  if (biohttp::is_blank(query)) {
    return(biohttp::status_no_data(
      source = "Europe PMC",
      detail = "no literature query was supplied"
    ))
  }
  res <- biohttp::get_json(
    EUROPEPMC_URL,
    path = "search",
    query = list(
      query = as.character(query),
      format = "json",
      pageSize = 1,
      resultType = "idlist"
    ),
    source = "Europe PMC",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  failed <- europepmc_body_error(res)
  if (!is.null(failed)) {
    return(failed)
  }
  count <- europepmc_parse_count(res$data)
  # An absent hitCount is a malformed answer, unlike a hitCount of 0.
  if (is.na(count)) {
    return(biohttp::status_no_data(
      source = "Europe PMC",
      http = res$http,
      detail = "Europe PMC returned no hit count"
    ))
  }
  biohttp::status_ok(
    data = list(
      count = count,
      query = as.character(query),
      source_url = paste0(
        EUROPEPMC_WEB,
        "/search?query=",
        utils::URLencode(as.character(query), reserved = TRUE)
      )
    ),
    source = "Europe PMC",
    http = res$http
  )
}
