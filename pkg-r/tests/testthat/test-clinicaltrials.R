# The fixtures are live responses for the client's own fields: neurofibromatosis
# with selumetinib in two pages of 20 (36 studies), the single study
# NCT02387840 through filter.ids, and a condition nothing matches. The first
# page's nextPageToken is replaced with "page-2-token", because the real token
# looks like a credential to the secret scan.

# --- The parser on the recorded pages ----------------------------------------

test_that("the recorded first page parses as expected", {
  body <- read_fixture("clinicaltrials_nf1_selumetinib_p1.json")
  out <- clinicaltrials_parse_studies(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 20L)
  expect_identical(
    names(out),
    c(
      "nct_id",
      "brief_title",
      "overall_status",
      "study_type",
      "phases",
      "conditions",
      "interventions",
      "start_date",
      "has_results",
      "source_url"
    )
  )
  first <- out[1, ]
  expect_identical(first$nct_id, "NCT06735820")
  expect_identical(first$overall_status, "RECRUITING")
  expect_identical(first$study_type, "INTERVENTIONAL")
  expect_identical(first$phases[[1]], c("PHASE1", "PHASE2"))
  expect_identical(
    first$conditions[[1]],
    c(
      "Malignant Peripheral Nerve Sheath Tumor (MPNST)",
      "Neurofibromatosis 1 (NF1)",
      "Atypical Neurofibroma"
    )
  )
  expect_identical(first$interventions[[1]], c("APG-115", "Selumetinib"))
  expect_identical(first$start_date, "2026-06-01")
  expect_false(first$has_results)
  expect_identical(
    first$source_url,
    "https://clinicaltrials.gov/study/NCT06735820"
  )
})

test_that("the multi-valued fields are list columns of character vectors", {
  out <- clinicaltrials_parse_studies(
    read_fixture("clinicaltrials_nf1_selumetinib_p1.json")
  )

  for (col in c("phases", "conditions", "interventions")) {
    expect_type(out[[col]], "list")
    expect_true(all(vapply(out[[col]], is.character, logical(1))))
  }
})

# --- Quirk: a match is on a search area, not on the listed field -------------

test_that("a study that lists no intervention is still a row", {
  # NCT06360406 matched intervention "selumetinib" through its titles. It is
  # observational and has no interventions module. Filtering rows against the
  # search text would drop it.
  body <- read_fixture("clinicaltrials_nf1_selumetinib_p1.json")
  out <- clinicaltrials_parse_studies(body)

  expect_identical(nrow(out), length(body$studies))
  row <- out[out$nct_id == "NCT06360406", ]
  expect_identical(nrow(row), 1L)
  expect_identical(row$interventions[[1]], character())
  expect_match(row$brief_title, "Selumetinib")
})

# --- Quirk: observational and expanded access studies have no phase ---------

test_that("an absent phase is a zero-length vector and an absent date is NA", {
  out <- clinicaltrials_parse_studies(
    read_fixture("clinicaltrials_nf1_selumetinib_p1.json")
  )

  observational <- out[out$nct_id == "NCT06360406", ]
  expect_identical(observational$study_type, "OBSERVATIONAL")
  expect_identical(observational$phases[[1]], character())

  # The expanded access record has neither a phase nor a start date.
  expanded <- out[out$nct_id == "NCT03259633", ]
  expect_identical(expanded$study_type, "EXPANDED_ACCESS")
  expect_identical(expanded$phases[[1]], character())
  expect_identical(expanded$start_date, NA_character_)
})

test_that("a phase of NA is the string the registry sends, not a missing value", {
  # "NA" is the registry's code for Not Applicable. Turning it into NA would
  # make it look like a study with no phase field.
  out <- clinicaltrials_parse_studies(
    read_fixture("clinicaltrials_nct02387840.json")
  )

  expect_identical(out$nct_id, "NCT02387840")
  expect_identical(out$phases[[1]], "NA")
  expect_false(anyNA(out$phases[[1]]))
})

test_that("a start date given to the month only is kept as written", {
  out <- clinicaltrials_parse_studies(
    read_fixture("clinicaltrials_nct02387840.json")
  )
  expect_identical(out$start_date, "2015-03")
})

# --- Quirk: hasResults sits outside protocolSection ---------------------------

test_that("has_results is read from the study itself", {
  out <- clinicaltrials_parse_studies(
    read_fixture("clinicaltrials_nf1_selumetinib_p1.json")
  )

  expect_type(out$has_results, "logical")
  expect_identical(
    out$nct_id[out$has_results],
    c("NCT05309668", "NCT04924608", "NCT03433183")
  )
  expect_true(
    clinicaltrials_parse_studies(
      read_fixture("clinicaltrials_nct02387840.json")
    )$has_results
  )
})

test_that("an absent hasResults is NA, not FALSE", {
  body <- list(
    studies = list(
      list(
        protocolSection = list(
          identificationModule = list(nctId = "NCT1"),
          hasResults = TRUE
        )
      )
    )
  )
  # The API puts hasResults outside protocolSection, so a copy inside it is
  # not read.
  expect_identical(clinicaltrials_parse_studies(body)$has_results, NA)
})

# --- Empty and malformed bodies ----------------------------------------------

test_that("no studies is NULL, not an error", {
  expect_null(
    clinicaltrials_parse_studies(read_fixture("clinicaltrials_empty.json"))
  )
  expect_null(clinicaltrials_parse_studies(list(studies = list())))
  expect_null(clinicaltrials_parse_studies(list()))
  expect_null(clinicaltrials_parse_studies(NULL))
})

test_that("a record with no NCT id is dropped and the links stay on their rows", {
  # tibble() sees an earlier column, not the local variable of the same name,
  # so nct_id[keep] inside it would subset the kept ids a second time.
  study <- function(id, title) {
    list(
      protocolSection = list(
        identificationModule = list(nctId = id, briefTitle = title)
      )
    )
  }
  body <- list(
    studies = list(
      study("NCT1", "a"),
      study("", "no id"),
      study("NCT2", "b"),
      list(
        protocolSection = list(
          identificationModule = list(briefTitle = "no id either")
        )
      ),
      study("NCT3", "c")
    )
  )
  out <- clinicaltrials_parse_studies(body)

  expect_identical(out$nct_id, c("NCT1", "NCT2", "NCT3"))
  expect_identical(out$brief_title, c("a", "b", "c"))
  expect_identical(basename(out$source_url), out$nct_id)
})

# --- The request -------------------------------------------------------------

# Answers every request with `body` and keeps the parsed query of each.
clinicaltrials_recorder <- function(seen, body = '{"studies":[]}') {
  function(req) {
    seen$queries <- c(seen$queries, list(httr2::url_parse(req$url)$query))
    seen$urls <- c(seen$urls, req$url)
    mock_json(body)
  }
}

test_that("the search goes into query.cond, query.intr and query.term", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinicaltrials_recorder(seen))

  clinicaltrials_studies(
    "neurofibromatosis",
    intervention = "selumetinib",
    term = "NF1"
  )

  q <- seen$queries[[1]]
  expect_match(seen$urls[[1]], "^https://clinicaltrials.gov/api/v2/studies\\?")
  expect_identical(q[["query.cond"]], "neurofibromatosis")
  expect_identical(q[["query.intr"]], "selumetinib")
  expect_identical(q[["query.term"]], "NF1")
  expect_identical(q$countTotal, "true")
  expect_identical(q$pageSize, "100")
  expect_null(q$pageToken)
})

test_that("only the fields the parser reads are requested", {
  # Without `fields` every study comes whole.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinicaltrials_recorder(seen))

  clinicaltrials_studies("neurofibromatosis")

  fields <- strsplit(seen$queries[[1]]$fields, ",", fixed = TRUE)[[1]]
  expect_setequal(
    fields,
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
    )
  )
})

test_that("a search left out is not sent at all", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinicaltrials_recorder(seen))

  clinicaltrials_studies(intervention = "selumetinib")

  q <- seen$queries[[1]]
  expect_identical(q[["query.intr"]], "selumetinib")
  expect_false("query.cond" %in% names(q))
  expect_false("query.term" %in% names(q))
})

test_that("the search text is encoded, not pasted into the URL", {
  # Quotes and operators are Essie syntax and go through as written. A space,
  # a quote or an ampersand has to arrive encoded, or it would end the value.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinicaltrials_recorder(seen))

  text <- "\"lung cancer\" AND (smoking OR tobacco) & more"
  clinicaltrials_studies(text)

  expect_identical(seen$queries[[1]][["query.cond"]], text)
  expect_false(grepl(" ", seen$urls[[1]], fixed = TRUE))
  expect_false(grepl("& more", seen$urls[[1]], fixed = TRUE))
})

test_that("the search text is trimmed and a newline becomes a space", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinicaltrials_recorder(seen))

  clinicaltrials_studies("  neurofibromatosis\ntype 1 \t")

  expect_identical(
    seen$queries[[1]][["query.cond"]],
    "neurofibromatosis type 1"
  )
})

# --- Quirk: no search text means every study ---------------------------------

test_that("no search text is no_data and never reaches the network", {
  # With no query parameter the API returns every study it has.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"studies":[]}')
  })

  expect_identical(clinicaltrials_studies()$status, "no_data")
  expect_identical(clinicaltrials_studies("", "  ", NA)$status, "no_data")
  expect_identical(clinicaltrials_studies(NULL)$status, "no_data")
  expect_identical(calls, 0L)
})

# --- Caller errors -----------------------------------------------------------

test_that("several values in one argument are refused before any request", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"studies":[]}')
  })

  expect_error(clinicaltrials_studies(c("NF1", "NF2")), "`condition`")
  expect_error(
    clinicaltrials_studies("NF1", intervention = c("a", "b")),
    "`intervention`"
  )
  expect_error(clinicaltrials_studies(term = c("a", "b")), "`term`")
  expect_identical(calls, 0L)
})

test_that("a page size over the API's 1000 is refused before any request", {
  # The API cuts pageSize=1001 to 1000 and reads 0 as its default of 10, both
  # without an error, so the page size asked for would not be the one served.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"studies":[]}')
  })

  expect_error(clinicaltrials_studies("NF1", page_size = 1001), "page_size")
  expect_error(clinicaltrials_studies("NF1", page_size = 0), "page_size")
  expect_error(clinicaltrials_studies("NF1", page_size = NA), "page_size")
  expect_error(clinicaltrials_studies("NF1", page_size = "50"), "page_size")
  expect_error(clinicaltrials_studies("NF1", max_pages = 0), "max_pages")
  expect_identical(calls, 0L)
})

test_that("max_pages has to be finite", {
  # The cap is what ends the paging when the API keeps sending tokens.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"studies":[]}')
  })

  expect_error(clinicaltrials_studies("NF1", max_pages = Inf), "finite")
  expect_error(clinicaltrials_studies("NF1", max_pages = NA), "max_pages")
  expect_identical(calls, 0L)
})

test_that("a page size of exactly 1000 is sent", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinicaltrials_recorder(seen))

  clinicaltrials_studies("NF1", page_size = 1000)

  expect_identical(seen$queries[[1]]$pageSize, "1000")
})

# --- Answers -----------------------------------------------------------------

test_that("an empty answer is no_data and names the search", {
  reset_transport()
  body <- read_fixture_text("clinicaltrials_empty.json")
  httr2::local_mocked_responses(function(req) mock_json(body))

  res <- clinicaltrials_studies("zzqqxxnotacondition", intervention = "x")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "condition \"zzqqxxnotacondition\"", fixed = TRUE)
  expect_match(res$detail, "intervention \"x\"", fixed = TRUE)
})

test_that("a failed request passes its envelope straight through", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 500)
  })

  res <- clinicaltrials_studies("neurofibromatosis")

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$source, "ClinicalTrials.gov")
  reset_transport()
})

# --- Quirk: search text the API cannot parse is a 400 -------------------------

test_that("a 400 says the search text could not be parsed", {
  # The API's plain-text reason does not reach the envelope, so the client
  # says what a 400 from this endpoint means.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(
      status_code = 400L,
      headers = list(`content-type` = "text/plain; charset=UTF-8"),
      body = charToRaw(
        "Error parsing query in Conditions or disease: missing ')' at '<EOF>'"
      )
    )
  })

  res <- clinicaltrials_studies("(lung")

  expect_false(res$ok)
  expect_identical(res$http, 400L)
  expect_match(res$detail, "Essie syntax")
  expect_match(res$detail, "unbalanced parenthesis")
  reset_transport()
})

# --- Quirk: the results come in pages, chained by a token --------------------

# Serves the two recorded pages the way the API does: the first page without a
# pageToken, the second for the token the first page carries.
clinicaltrials_paged_mock <- function(seen) {
  p1 <- read_fixture_text("clinicaltrials_nf1_selumetinib_p1.json")
  p2 <- read_fixture_text("clinicaltrials_nf1_selumetinib_p2.json")
  token <- read_fixture("clinicaltrials_nf1_selumetinib_p1.json")$nextPageToken
  function(req) {
    q <- httr2::url_parse(req$url)$query
    seen$queries <- c(seen$queries, list(q))
    if (is.null(q$pageToken)) {
      return(mock_json(p1))
    }
    if (identical(q$pageToken, token)) {
      return(mock_json(p2))
    }
    mock_json("Incorrect pageToken format", status = 400L)
  }
}

test_that("every page is read, following the token", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinicaltrials_paged_mock(seen))

  res <- clinicaltrials_studies(
    "neurofibromatosis",
    intervention = "selumetinib",
    page_size = 20
  )

  expect_true(res$ok)
  expect_null(res$detail)
  out <- biohttp::body_or_null(res)
  p1 <- read_fixture("clinicaltrials_nf1_selumetinib_p1.json")
  p2 <- read_fixture("clinicaltrials_nf1_selumetinib_p2.json")
  ids <- function(body) {
    vapply(
      body$studies,
      function(s) s$protocolSection$identificationModule$nctId,
      character(1)
    )
  }
  # The second page has no totalCount and no token, and it is the end.
  expect_null(p2$totalCount)
  expect_null(p2$nextPageToken)
  expect_identical(nrow(out), 36L)
  expect_identical(out$nct_id, c(ids(p1), ids(p2)))
  expect_length(seen$queries, 2L)
})

test_that("the next page repeats the search with the token added", {
  # The spec asks for the same parameters on every page; only the token (and
  # pageSize or countTotal) may change.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinicaltrials_paged_mock(seen))

  clinicaltrials_studies(
    "neurofibromatosis",
    intervention = "selumetinib",
    page_size = 20
  )

  first <- seen$queries[[1]]
  second <- seen$queries[[2]]
  expect_identical(
    second$pageToken,
    read_fixture("clinicaltrials_nf1_selumetinib_p1.json")$nextPageToken
  )
  second$pageToken <- NULL
  expect_identical(second, first)
})

test_that("max_pages stops the paging and the envelope says so", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinicaltrials_paged_mock(seen))

  res <- clinicaltrials_studies(
    "neurofibromatosis",
    intervention = "selumetinib",
    page_size = 20,
    max_pages = 1
  )

  expect_true(res$ok)
  expect_length(seen$queries, 1L)
  expect_identical(nrow(biohttp::body_or_null(res)), 20L)
  # The total comes from the first page's totalCount.
  expect_match(res$detail, "read 20 of 36 studies")
  expect_match(res$detail, "max_pages")
})

test_that("an empty page with a token is not the end", {
  # The spec says a page can hold an empty studies array. Only a missing token
  # marks the last page.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  study <- function(id) {
    list(protocolSection = list(identificationModule = list(nctId = id)))
  }
  pages <- list(
    list(
      totalCount = 3L,
      studies = list(study("NCT1"), study("NCT2")),
      nextPageToken = "a"
    ),
    list(studies = list(), nextPageToken = "b"),
    list(studies = list(study("NCT3")))
  )
  httr2::local_mocked_responses(function(req) {
    q <- httr2::url_parse(req$url)$query
    seen$tokens <- c(seen$tokens, q$pageToken %||% "")
    page <- switch(q$pageToken %||% "", a = 2L, b = 3L, 1L)
    mock_json(jsonlite::toJSON(pages[[page]], auto_unbox = TRUE))
  })

  res <- clinicaltrials_studies("neurofibromatosis")

  expect_true(res$ok)
  expect_identical(seen$tokens, c("", "a", "b"))
  expect_identical(
    biohttp::body_or_null(res)$nct_id,
    c("NCT1", "NCT2", "NCT3")
  )
  expect_null(res$detail)
})

test_that("a failed later page fails the call instead of returning a short table", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  p1 <- read_fixture_text("clinicaltrials_nf1_selumetinib_p1.json")
  httr2::local_mocked_responses(function(req) {
    if (is.null(httr2::url_parse(req$url)$query$pageToken)) {
      return(mock_json(p1))
    }
    httr2::response(status_code = 500)
  })

  res <- clinicaltrials_studies(
    "neurofibromatosis",
    intervention = "selumetinib",
    page_size = 20
  )

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_null(res$data)
  reset_transport()
})

test_that("a 400 on a later page blames the page token, not the search", {
  # The search text was accepted on page 1 and is sent again unchanged, so a
  # 400 on page 2 cannot be an Essie syntax error.
  skip_if_not_installed("jsonlite")
  reset_transport()
  p1 <- read_fixture_text("clinicaltrials_nf1_selumetinib_p1.json")
  httr2::local_mocked_responses(function(req) {
    if (is.null(httr2::url_parse(req$url)$query$pageToken)) {
      return(mock_json(p1))
    }
    httr2::response(
      status_code = 400L,
      headers = list(`content-type` = "text/plain; charset=UTF-8"),
      body = charToRaw("Incorrect pageToken format")
    )
  })

  res <- clinicaltrials_studies(
    "neurofibromatosis",
    intervention = "selumetinib",
    page_size = 20
  )

  expect_false(res$ok)
  expect_identical(res$http, 400L)
  expect_null(res$data)
  expect_match(res$detail, "Page 2 failed", fixed = TRUE)
  expect_match(res$detail, "refused the page token", fixed = TRUE)
  expect_no_match(res$detail, "Essie", fixed = TRUE)
  reset_transport()
})

test_that("a page token sent before stops the paging with an error", {
  # A cached page answers the same token again, so following it would add
  # the same studies on every page.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  study <- function(id) {
    list(protocolSection = list(identificationModule = list(nctId = id)))
  }
  pages <- list(
    "1" = list(
      totalCount = 9L,
      studies = list(study("NCT1")),
      nextPageToken = "a"
    ),
    a = list(studies = list(study("NCT2")), nextPageToken = "b"),
    b = list(studies = list(study("NCT3")), nextPageToken = "a")
  )
  httr2::local_mocked_responses(function(req) {
    q <- httr2::url_parse(req$url)$query
    seen$tokens <- c(seen$tokens, q$pageToken %||% "")
    page <- pages[[q$pageToken %||% "1"]]
    mock_json(jsonlite::toJSON(page, auto_unbox = TRUE))
  })

  res <- clinicaltrials_studies("neurofibromatosis", max_pages = 100)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_identical(seen$tokens, c("", "a", "b"))
  expect_match(res$detail, "page 3 with a page token that was already sent")
})

test_that("a page that answers with its own token is an error, even at the cap", {
  # The check runs before the max_pages cap on purpose: an ok result would
  # tell the caller to raise max_pages, and the next read would loop.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  study <- function(id) {
    list(protocolSection = list(identificationModule = list(nctId = id)))
  }
  pages <- list(
    "1" = list(
      totalCount = 9L,
      studies = list(study("NCT1")),
      nextPageToken = "a"
    ),
    a = list(studies = list(study("NCT2")), nextPageToken = "a")
  )
  httr2::local_mocked_responses(function(req) {
    q <- httr2::url_parse(req$url)$query
    seen$tokens <- c(seen$tokens, q$pageToken %||% "")
    page <- pages[[q$pageToken %||% "1"]]
    mock_json(jsonlite::toJSON(page, auto_unbox = TRUE))
  })

  res <- clinicaltrials_studies("neurofibromatosis", max_pages = 2)

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_identical(seen$tokens, c("", "a"))
  expect_match(res$detail, "page 2 with a page token that was already sent")
})
