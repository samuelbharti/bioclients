# ClinicalTrials.gov: the registered studies for a condition, an intervention,
# or both.
#
# One GET to /studies per page, with the search text in `query.cond`,
# `query.intr` and `query.term`. The API has no field for a MONDO or EFO id,
# so a disease goes in as its name. The fields each parameter searches, and
# their weights, are listed at /api/v2/studies/search-areas.
#
# Each page with more after it carries `nextPageToken`, and the next request
# sends it back as `pageToken` with the same search parameters. A page can
# hold an empty `studies` array, so only a missing token marks the last page.
# The pages cannot be fetched together, because each token comes from the
# page before it. `totalCount` comes with the first page only, and only when
# `countTotal=true` is sent.
#
# `fields` asks for the nine fields the parser reads. The study objects keep
# their nesting with or without it, so the parser also reads a whole study.
#
# A request with no query parameter returns every study in the registry, so a
# call with no condition, intervention or term is `no_data` and is never sent.
#
# Endpoint: https://clinicaltrials.gov/api/v2

CLINICALTRIALS_URL <- "https://clinicaltrials.gov/api/v2"
CLINICALTRIALS_WEB <- "https://clinicaltrials.gov/study"

# The most studies ClinicalTrials.gov sends per page. A larger pageSize is cut
# to this without an error.
CLINICALTRIALS_PAGE_MAX <- 1000L

# The fields the parser reads, by their names in the API's data structure.
# Without `fields` the API sends each study whole, many times larger.
CLINICALTRIALS_FIELDS <- paste(
  c(
    "NCTId",
    "BriefTitle",
    "OverallStatus",
    "StudyType",
    "Phase",
    "Condition",
    "InterventionName",
    "StartDate",
    "HasResults"
  ),
  collapse = ","
)

# A JSON array of strings as a character vector, zero-length when absent.
clinicaltrials_strings <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return(character())
  }
  as.character(unlist(x, use.names = FALSE))
}

# One search text, trimmed, or NULL when blank. Control characters such as a
# newline become spaces. Everything else is kept, because quotes, parentheses
# and AREA[] are Essie syntax the caller may mean. httr2 encodes the value as a
# query parameter.
clinicaltrials_text <- function(x) {
  if (biohttp::is_blank(x)) {
    return(NULL)
  }
  cleaned <- trimws(gsub("[[:cntrl:]]+", " ", as.character(x)))
  if (nzchar(cleaned)) cleaned else NULL
}

# The sentence added to the detail of a 400. The first page is where the API
# reads the search text. A later page sends the same search text, which the
# first page passed, so a 400 there is about the page token.
clinicaltrials_400_hint <- function(page) {
  if (page == 1L) {
    return(paste0(
      ". ClinicalTrials.gov answers 400 to search text it cannot parse",
      " as Essie syntax, such as an unbalanced parenthesis or quote."
    ))
  }
  paste0(
    ". Page ",
    page,
    " failed: ClinicalTrials.gov refused the page token that page ",
    page - 1L,
    " sent. The search text was accepted on page 1."
  )
}

#' Turn a ClinicalTrials.gov studies response into a table
#'
#' Needs no network.
#'
#' `phases`, `conditions` and `interventions` are list columns of character
#' vectors, because a study lists any number of each and a joined string would
#' have to be split again before use. A study with none has a zero-length
#' vector, not `NA`. Observational and expanded access studies have no phase.
#'
#' The other columns are single values. `overall_status`, `study_type` and the
#' entries of `phases` are the registry's codes as sent, such as `"RECRUITING"`,
#' `"INTERVENTIONAL"` and `"PHASE2"`. A phase of `"NA"` is the registry's code
#' for "Not Applicable", a string, not a missing value. `start_date` is a
#' string because the registry gives some dates to the month only, such as
#' `"2015-03"`.
#'
#' @param body A parsed ClinicalTrials.gov `studies` response, or several pages
#'   joined into one list under `studies`.
#'
#' @return A tibble with one row per study, in the order of `body`: `nct_id`,
#'   `brief_title`, `overall_status`, `study_type`, `phases`, `conditions`,
#'   `interventions` (the intervention names), `start_date`, `has_results` (a
#'   logical, `NA` when the response does not say), and `source_url`, the
#'   study's page. A record with no NCT id is dropped. `NULL` when there are no
#'   studies.
#'
#' @inherit clinicaltrials_studies references
#'
#' @examples
#' body <- list(studies = list(list(
#'   protocolSection = list(
#'     identificationModule = list(
#'       nctId = "NCT04495127",
#'       briefTitle = "Selumetinib Paediatric NF1 Japan Study"
#'     ),
#'     statusModule = list(
#'       overallStatus = "COMPLETED",
#'       startDateStruct = list(date = "2020-08-31")
#'     ),
#'     conditionsModule = list(conditions = list("Neurofibromatosis Type 1")),
#'     designModule = list(studyType = "INTERVENTIONAL", phases = list("PHASE1")),
#'     armsInterventionsModule = list(
#'       interventions = list(list(name = "Selumetinib"))
#'     )
#'   ),
#'   hasResults = FALSE
#' )))
#' clinicaltrials_parse_studies(body)
#'
#' @export
clinicaltrials_parse_studies <- function(body) {
  records <- biohttp::pluck_at(body, "studies")
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  nct_id <- col_chr(records, "protocolSection", "identificationModule", "nctId")
  keep <- !is.na(nct_id) & nzchar(nct_id)
  if (!any(keep)) {
    return(NULL)
  }
  # Subset once, outside tibble(). Inside it, `nct_id` names the column just
  # built, so nct_id[keep] there would subset the kept ids a second time.
  kept <- nct_id[keep]
  records <- records[keep]
  protocol <- function(rec, ...) {
    biohttp::pluck_at(rec, "protocolSection", ...)
  }
  tibble::tibble(
    nct_id = kept,
    brief_title = trimws(
      col_chr(records, "protocolSection", "identificationModule", "briefTitle")
    ),
    overall_status = col_chr(
      records,
      "protocolSection",
      "statusModule",
      "overallStatus"
    ),
    study_type = col_chr(
      records,
      "protocolSection",
      "designModule",
      "studyType"
    ),
    phases = lapply(records, function(rec) {
      clinicaltrials_strings(protocol(rec, "designModule", "phases"))
    }),
    conditions = lapply(records, function(rec) {
      clinicaltrials_strings(protocol(rec, "conditionsModule", "conditions"))
    }),
    interventions = lapply(records, function(rec) {
      items <- protocol(rec, "armsInterventionsModule", "interventions")
      names <- col_chr(items %||% list(), "name")
      unname(names[!is.na(names) & nzchar(names)])
    }),
    start_date = col_chr(
      records,
      "protocolSection",
      "statusModule",
      "startDateStruct",
      "date"
    ),
    # hasResults sits on the study itself, outside protocolSection.
    has_results = vapply(
      records,
      function(rec) {
        value <- biohttp::pluck_at(rec, "hasResults", default = NA)
        if (is.logical(value) && length(value) == 1L) value else NA
      },
      logical(1)
    ),
    source_url = paste0(CLINICALTRIALS_WEB, "/", kept)
  )
}

#' Search ClinicalTrials.gov for studies
#'
#' Finds the registered studies for a condition, optionally with an
#' intervention such as a drug, through the ClinicalTrials.gov API v2. At least
#' one of `condition`, `intervention` and `term` is needed. Several are combined,
#' so a study has to match each of them.
#'
#' Each value is read as Essie expression syntax, the search syntax of
#' ClinicalTrials.gov, so `"NF1 OR NF2"` and `"(head OR neck) AND pain"` work.
#' A condition or an intervention is matched against more than its own field:
#' the titles, the keywords and the MeSH terms count too. So a returned study can
#' list no intervention, or other conditions, and still be a match. Rows are not
#' filtered against the search text.
#'
#' The studies come in pages, chained by a token, and every page is read up to
#' `max_pages`. If `max_pages` ends the paging early, the result stays `ok` and
#' `detail` gives the number of studies read and the total. A failed page
#' after the first makes the call return that page's failing envelope and no
#' table. A page that carries a page token already sent ends the call with an
#' `"error"` envelope and no table, because the next page would repeat an
#' earlier one. The API does not sort the studies unless asked, and this
#' client does not ask, so rows come in the order the API sends them.
#'
#' @section Terms of use:
#' The ClinicalTrials.gov terms and conditions apply to all data from the site,
#' whatever the method of access, the API included. In any publication or
#' distribution of these data, the terms ask you to:
#'
#' * attribute the source of the data as ClinicalTrials.gov;
#' * keep the data current;
#' * clearly display the date the data were processed by ClinicalTrials.gov;
#' * state any changes made to the data, with a complete description of them.
#'
#' You may not claim proprietary rights to any part of the database, or present
#' it as anything other than a United States Government database. Some records
#' can be subject to the copyright of third parties. The API reports its data
#' version, a UTC timestamp, as `dataTimestamp` at
#' <https://clinicaltrials.gov/api/v2/version>. Full terms:
#' <https://clinicaltrials.gov/about-site/terms-conditions>.
#'
#' @section Rate limit:
#' ClinicalTrials.gov publishes no rate limit for the API, so no default
#' `throttle` is set. Pass one through `...` to space out a long run.
#'
#' @param condition A condition or disease, for example
#'   `"neurofibromatosis"`. One value: more than one is an error. Join several
#'   with `OR` in one string.
#' @param intervention An intervention or treatment, for example a drug name
#'   such as `"selumetinib"`. One value.
#' @param term Other search terms, matched against the NCT id, the titles, the
#'   conditions, the interventions and many other fields. One value.
#' @param page_size Studies per page, from 1 to 1000, the API's maximum. The
#'   API cuts a larger value to 1000 and reads 0 as its default of 10, without
#'   an error, so both are refused here.
#' @param max_pages The most pages to read, a finite number of 1 or more,
#'   which caps the number of requests. The result holds at most
#'   `page_size * max_pages` studies.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [clinicaltrials_parse_studies()]. `no_data` when nothing matches or no
#'   search text was given.
#'
#' @references
#' Tse T, Fain KM, Zarin DA (2018). How to avoid common problems when using
#' ClinicalTrials.gov in research: 10 issues to consider. BMJ 361, k1452.
#' \doi{10.1136/bmj.k1452}
#'
#' Service documentation: <https://clinicaltrials.gov/data-api/api>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(
#'   clinicaltrials_studies("neurofibromatosis", intervention = "selumetinib")
#' )
#' }
#'
#' @export
clinicaltrials_studies <- function(
  condition = NULL,
  intervention = NULL,
  term = NULL,
  page_size = 100,
  max_pages = 10,
  ...
) {
  if (
    !is.numeric(page_size) ||
      length(page_size) != 1 ||
      is.na(page_size) ||
      page_size < 1 ||
      page_size > CLINICALTRIALS_PAGE_MAX
  ) {
    stop(
      "page_size has to be between 1 and ",
      CLINICALTRIALS_PAGE_MAX,
      ", the most studies ClinicalTrials.gov sends per page",
      call. = FALSE
    )
  }
  if (
    !is.numeric(max_pages) ||
      length(max_pages) != 1 ||
      !is.finite(max_pages) ||
      max_pages < 1
  ) {
    stop("max_pages has to be a finite number, 1 or more", call. = FALSE)
  }
  hint <- "Call this once per search, or join several with OR in one string."
  check_one_value(condition, quote(condition), "condition", hint)
  check_one_value(intervention, quote(intervention), "intervention", hint)
  check_one_value(term, quote(term), "term", hint)
  searched <- list(
    condition = clinicaltrials_text(condition),
    intervention = clinicaltrials_text(intervention),
    term = clinicaltrials_text(term)
  )
  searched <- searched[!vapply(searched, is.null, logical(1))]
  if (length(searched) == 0) {
    return(biohttp::status_no_data(
      source = "ClinicalTrials.gov",
      detail = "no condition, intervention or term was supplied"
    ))
  }
  about <- paste(
    paste0(names(searched), " \"", unlist(searched), "\""),
    collapse = ", "
  )
  # Every page carries the same search parameters; only pageToken changes.
  query <- list(
    query.cond = searched$condition,
    query.intr = searched$intervention,
    query.term = searched$term,
    fields = CLINICALTRIALS_FIELDS,
    countTotal = "true",
    pageSize = as.integer(page_size)
  )
  records <- list()
  token <- NULL
  sent <- character()
  total <- NA_real_
  http <- NA_integer_
  pages <- 0L
  repeat {
    res <- biohttp::get_json(
      CLINICALTRIALS_URL,
      path = "studies",
      query = c(query, list(pageToken = token)),
      source = "ClinicalTrials.gov",
      ...
    )
    if (!isTRUE(res$ok)) {
      if (identical(res$http, 400L)) {
        res$detail <- paste0(
          res$detail %||% "ClinicalTrials.gov returned HTTP 400",
          clinicaltrials_400_hint(pages + 1L)
        )
      }
      return(res)
    }
    pages <- pages + 1L
    if (pages == 1L) {
      # Only the first page carries the total.
      total <- num_at(res$data, "totalCount")
      http <- res$http
    }
    records <- c(
      records,
      biohttp::pluck_at(res$data, "studies", default = list())
    )
    sent <- c(sent, token)
    # The last page has no token. An empty page with a token is not the end.
    token <- chr_at(res$data, "nextPageToken")
    if (is.na(token) || !nzchar(token)) {
      token <- NULL
      break
    }
    # biohttp caches each page by its URL, so a token sent before brings back
    # the same page and the same token. Following it would add the same
    # studies again on every page up to max_pages.
    if (token %in% sent) {
      return(biohttp::status_error(
        source = "ClinicalTrials.gov",
        http = res$http,
        detail = paste0(
          "ClinicalTrials.gov answered page ",
          pages,
          " with a page token that was already sent, so the next page would",
          " repeat an earlier one. The paging stopped with no table."
        )
      ))
    }
    if (pages >= max_pages) {
      break
    }
  }
  # A token left over means max_pages stopped the paging before the last page.
  # The result stays ok, and `detail` gives the studies read and the total.
  capped <- NULL
  if (!is.null(token)) {
    capped <- paste0(
      "read ",
      length(records),
      if (is.na(total)) "" else paste0(" of ", as.integer(total)),
      " studies, because max_pages = ",
      max_pages,
      " stopped the paging. Raise max_pages or page_size to read the rest."
    )
  }
  parsed <- clinicaltrials_parse_studies(list(studies = records))
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "ClinicalTrials.gov",
      http = http,
      detail = paste0(
        "ClinicalTrials.gov has no studies for ",
        about,
        if (is.null(capped)) "" else paste0(" in the pages read: ", capped)
      )
    ))
  }
  biohttp::envelope(
    "ok",
    data = parsed,
    source = "ClinicalTrials.gov",
    http = http,
    detail = capped
  )
}
