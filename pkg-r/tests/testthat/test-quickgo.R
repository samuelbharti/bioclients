# --- The ported fixture, which has to pass unchanged -------------------------

test_that("the ported QuickGO fixture parses as expected", {
  body <- read_fixture("quickgo_nf1.json")
  out <- quickgo_parse_annotations(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$go_id[1], "GO:0001937")
  expect_identical(
    out$go_name[1],
    "negative regulation of endothelial cell proliferation"
  )
  expect_identical(out$evidence[1], "IMP")
  expect_identical(out$reference[1], "PMID:16648142")
})

# --- One row per term, not per evidence line ---------------------------------

test_that("a term repeated across evidence lines collapses to one row", {
  # GO repeats a term once per supporting piece of evidence, so a gene with 20
  # distinct functions can arrive as 100 rows. Counting raw rows overstates how
  # many things a gene is annotated to.
  body <- read_fixture("quickgo_nf1.json")
  out <- quickgo_parse_annotations(body)

  expect_lt(nrow(out), length(body$results))
  expect_false(any(duplicated(out$go_id)))
})

test_that("the first evidence line for a term is the one kept", {
  body <- list(
    results = list(
      list(goId = "GO:1", goName = "a", goEvidence = "IMP"),
      list(goId = "GO:1", goName = "a", goEvidence = "IEA")
    )
  )
  expect_identical(quickgo_parse_annotations(body)$evidence, "IMP")
})

# --- Only GO ids count -------------------------------------------------------

test_that("a row whose goId is not a GO id is dropped", {
  body <- list(
    results = list(
      list(goId = "UniProtKB:P21359", goName = "not a term"),
      list(goId = "GO:0001937", goName = "real")
    )
  )
  expect_identical(quickgo_parse_annotations(body)$go_id, "GO:0001937")
})

test_that("no results is NULL", {
  expect_null(quickgo_parse_annotations(list(results = list())))
  expect_null(quickgo_parse_annotations(list()))
})

# --- The request -------------------------------------------------------------

test_that("goName is requested, because ids alone are unreadable", {
  # Without includeFields=goName, QuickGO sends the GO id and no label, which is
  # enough to count terms and not enough to read them.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"results":[]}')
  })

  quickgo_annotations("P21359")

  expect_match(url, "includeFields=goName", fixed = TRUE)
  expect_match(url, "geneProductId=UniProtKB%3AP21359")
  expect_match(url, "aspect=biological_process", fixed = TRUE)
})

test_that("the aspect is checked before it goes into the query", {
  reset_transport()
  expect_error(quickgo_annotations("P21359", aspect = "anything"))
})

test_that("another aspect can be asked for", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"results":[]}')
  })

  quickgo_annotations("P21359", aspect = "molecular_function")

  expect_match(url, "aspect=molecular_function", fixed = TRUE)
})

test_that("the accession is checked before it goes into the query", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"results":[]}')
  })

  # A value with stray characters is refused, not stripped and joined into an
  # accession nobody asked for. A lower-case accession is upper-cased.
  expect_identical(quickgo_annotations("p21359!bad")$status, "no_data")
  expect_null(url)

  quickgo_annotations("p21359")

  expect_match(url, "UniProtKB%3AP21359&")
})

test_that("no usable accession never reaches the network", {
  reset_transport()
  expect_identical(quickgo_annotations("")$status, "no_data")
  expect_identical(quickgo_annotations(NULL)$status, "no_data")
})

# --- Each row's link points at its own term ----------------------------------

test_that("source_url names the term on its own row", {
  # tibble() sees an earlier column, not the local variable of the same name,
  # so go_id[keep] inside it subset the kept ids a second time. Every link after
  # the first repeated term then pointed at the wrong term.
  body <- list(
    results = list(
      list(goId = "GO:1", goName = "a"),
      list(goId = "GO:1", goName = "a"),
      list(goId = "GO:2", goName = "b"),
      list(goId = "GO:3", goName = "c")
    )
  )
  out <- quickgo_parse_annotations(body)

  expect_identical(out$go_id, c("GO:1", "GO:2", "GO:3"))
  expect_identical(basename(out$source_url), out$go_id)
})

# --- Paging ------------------------------------------------------------------

# A mock QuickGO that serves `pages` pages of two evidence lines each, with a
# new term on every line, and reads `page` the way QuickGO does.
quickgo_page_mock <- function(pages, seen) {
  function(req) {
    page <- as.integer(httr2::url_parse(req$url)$query$page %||% 1L)
    seen$pages <- c(seen$pages, page)
    lines <- lapply(seq_len(2), function(i) {
      list(goId = sprintf("GO:%d%d", page, i), goName = "x")
    })
    body <- list(
      numberOfHits = 2L * pages,
      results = lines,
      pageInfo = list(resultsPerPage = 2L, current = page, total = pages)
    )
    mock_json(jsonlite::toJSON(body, auto_unbox = TRUE))
  }
}

test_that("every page is read, not only the first", {
  # TP53 has 155 biological process lines. One page of 100 gave 44 terms with
  # no sign that more existed.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(quickgo_page_mock(3L, seen))

  res <- quickgo_annotations("P04637")

  expect_true(res$ok)
  expect_identical(sort(seen$pages), 1:3)
  expect_identical(
    biohttp::body_or_null(res)$go_id,
    c("GO:11", "GO:12", "GO:21", "GO:22", "GO:31", "GO:32")
  )
  expect_null(res$detail)
})

test_that("max_pages stops the paging and the envelope says so", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(quickgo_page_mock(3L, seen))

  res <- quickgo_annotations("P04637", max_pages = 2)

  expect_true(res$ok)
  expect_identical(sort(seen$pages), 1:2)
  expect_identical(nrow(biohttp::body_or_null(res)), 4L)
  expect_match(res$detail, "read 4 of 6 annotation lines")
  expect_match(res$detail, "max_pages")
})

test_that("a page size over QuickGO's 200 is refused before any request", {
  # QuickGO answers HTTP 400 to limit=500.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"results":[]}')
  })

  expect_error(quickgo_annotations("P21359", limit = 500), "limit")
  expect_identical(calls, 0L)
})
