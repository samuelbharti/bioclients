# --- The recorded fixture ---------------------------------------------------

test_that("the recorded HPO fixture parses as expected", {
  body <- read_fixture("hpo_tp53.json")
  out <- hpo_parse_diseases(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 4L)
  expect_identical(out$id[1], "OMIM:151623")
  expect_identical(out$name[1], "Li-Fraumeni syndrome")
  expect_identical(out$mondo[1], "MONDO:0018875")
})

test_that("the same body carries phenotypes as a separate table", {
  body <- read_fixture("hpo_tp53.json")
  out <- hpo_parse_phenotypes(body)

  expect_identical(nrow(out), 2L)
  expect_identical(out$id, c("HP:0003002", "HP:0006744"))
})

test_that("an explicit null description reads as NA, not an error", {
  # Every disease in the fixture sends description: null, so a parser that
  # assumed prose here would fail on the common case.
  body <- read_fixture("hpo_tp53.json")
  expect_true(all(is.na(hpo_parse_diseases(body)$description)))
})

test_that("both ids are kept, not just OMIM", {
  # HPO grounds a disease in OMIM, ORPHA, or DECIPHER, and the fixture has both
  # of the first two.
  body <- read_fixture("hpo_tp53.json")
  expect_true(any(grepl("^ORPHA:", hpo_parse_diseases(body)$id)))
})

# --- Empty shapes ------------------------------------------------------------

test_that("an absent or empty array is NULL, not a zero-row tibble", {
  expect_null(hpo_parse_diseases(list()))
  expect_null(hpo_parse_diseases(list(diseases = list())))
  expect_null(hpo_parse_phenotypes(list(phenotypes = list())))
})

test_that("a gene with diseases but no phenotypes still parses", {
  body <- list(diseases = list(list(id = "OMIM:1", name = "X")))
  expect_identical(nrow(hpo_parse_diseases(body)), 1L)
  expect_null(hpo_parse_phenotypes(body))
})

# --- The lookup key ----------------------------------------------------------

test_that("the request is keyed by NCBI Gene id", {
  # The path is network/annotation/NCBIGene:<id>. Anything but the numeric
  # Entrez id there is a request for an entity HPO does not have.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"diseases":[]}')
  })

  hpo_gene_annotation(7157)

  expect_match(url, "network/annotation/NCBIGene:7157", fixed = TRUE)
})

test_that("a symbol is refused, not sent as an id", {
  # TP53 in the id slot would be a live request that comes back empty, which
  # reads as "HPO has nothing for this gene".
  reset_transport()
  res <- hpo_gene_annotation("TP53")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "NCBI Gene id")
})

test_that("a blank id never reaches the network", {
  reset_transport()
  expect_identical(hpo_gene_annotation("")$status, "no_data")
  expect_identical(hpo_gene_annotation(NULL)$status, "no_data")
})

# --- The client half ---------------------------------------------------------

test_that("both tables come back on one call", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"diseases":[{"id":"OMIM:151623","name":"Li-Fraumeni syndrome",',
      '"mondoId":"MONDO:0018875"}],',
      '"phenotypes":[{"id":"HP:0003002","name":"Breast carcinoma"}]}'
    ))
  })

  out <- biohttp::body_or_null(hpo_gene_annotation(7157))

  expect_identical(nrow(out$diseases), 1L)
  expect_identical(nrow(out$phenotypes), 1L)
  expect_match(out$source_url, "NCBIGene:7157", fixed = TRUE)
})

test_that("a gene HPO has no annotation for is no_data", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"diseases":[],"phenotypes":[]}')
  })

  expect_identical(hpo_gene_annotation(7157)$status, "no_data")
})

# --- Term search -------------------------------------------------------------

test_that("the recorded HPO search fixture parses as expected", {
  body <- read_fixture("hpo_search_seizure.json")
  out <- hpo_parse_search(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$id[1], "HP:0007207")
  expect_identical(out$name[1], "Photosensitive tonic-clonic seizure")
  expect_match(out$definition[1], "flashing or flickering light")
})

test_that("the descendant count comes through", {
  # It is what tells a broad term from a specific one without walking the DAG.
  body <- read_fixture("hpo_search_seizure.json")
  expect_equal(hpo_parse_search(body)$descendant_count[1], 0)
})

test_that("no match is NULL, not a zero-row tibble", {
  expect_null(hpo_parse_search(list(terms = list())))
  expect_null(hpo_parse_search(list()))
})

test_that("the search sends the text and the limit", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"terms":[]}')
  })

  hpo_search("seizure", limit = 5)

  expect_match(url, "hp/search", fixed = TRUE)
  expect_match(url, "q=seizure", fixed = TRUE)
  expect_match(url, "limit=5", fixed = TRUE)
})

test_that("a limit below 1 or not one number is refused before any request", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"terms":[],"totalCount":0}')
  })

  expect_error(hpo_search("seizure", limit = 0), "limit")
  expect_error(hpo_search("seizure", limit = -1), "limit")
  expect_error(hpo_search("seizure", limit = c(5, 10)), "limit")
  expect_error(hpo_search("seizure", limit = NA), "limit")
  expect_error(hpo_search("seizure", limit = "ten"), "limit")
  expect_error(hpo_search("seizure", limit = "0"), "limit")
  expect_error(hpo_search("seizure", limit = TRUE), "limit")
  expect_error(hpo_search("seizure", limit = NULL), "limit")
  expect_identical(calls, 0L)
})

test_that("a limit given as text is read as the number", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('{"terms":[{"id":"HP:0001250","name":"Seizure"}],"totalCount":1}')
  })

  res <- hpo_search("seizure", limit = "10")
  hpo_search("seizure", limit = "500")

  expect_identical(res$status, "ok")
  expect_match(urls[1], "limit=10(&|$)")
  expect_match(urls[2], "limit=100(&|$)")
})

test_that("fewer than 100 terms read of 100 or more says to raise limit", {
  # The fixture has 3 terms and a totalCount of 100.
  reset_transport()
  fixture <- read_fixture_text("hpo_search_seizure.json")
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- hpo_search("seizure", limit = 3)

  expect_match(
    res$detail,
    "Raise `limit`, up to 100, to read more",
    fixed = TRUE
  )
  expect_match(res$detail, "no more than 100 terms", fixed = TRUE)
})

test_that("a limit above 100 is sent as 100 and detail says more can match", {
  # HPO sends 100 terms for limit=500, and its totalCount stops at 100.
  reset_transport()
  terms <- paste0(
    '{"id":"HP:',
    sprintf("%07d", 1:100),
    '","name":"term"}',
    collapse = ","
  )
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json(paste0('{"terms":[', terms, '],"totalCount":100}'))
  })

  res <- hpo_search("seizure", limit = 500)

  expect_match(url, "limit=100", fixed = TRUE)
  expect_identical(res$status, "ok")
  expect_identical(nrow(biohttp::body_or_null(res)), 100L)
  expect_match(res$detail, "no more than 100 terms", fixed = TRUE)
})

test_that("more matches than terms read is ok with the numbers in detail", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"terms":[',
      '{"id":"HP:0007207","name":"Photosensitive tonic-clonic seizure"},',
      '{"id":"HP:0032855",',
      '"name":"Photosensitive myoclonic-tonic-clonic seizure"},',
      '{"id":"HP:0001327","name":"Photosensitive myoclonic seizure"}],',
      '"totalCount":5}'
    ))
  })

  res <- hpo_search("photosensitive", limit = 3)

  expect_identical(res$status, "ok")
  expect_identical(nrow(biohttp::body_or_null(res)), 3L)
  expect_match(res$detail, "read 3 of 5 matching terms", fixed = TRUE)
})

test_that("a total of 100 is reported as at least 100", {
  # HPO stops counting at 100, so a totalCount of 100 is a floor. The fixture
  # has 3 terms and a totalCount of 100.
  reset_transport()
  fixture <- read_fixture_text("hpo_search_seizure.json")
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- hpo_search("seizure", limit = 3)

  expect_identical(res$status, "ok")
  expect_match(
    res$detail,
    "read 3 of at least 100 matching terms",
    fixed = TRUE
  )
})

test_that("a search that reads 100 terms says that more can match", {
  reset_transport()
  terms <- paste0(
    '{"id":"HP:',
    sprintf("%07d", 1:100),
    '","name":"term"}',
    collapse = ","
  )
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0('{"terms":[', terms, '],"totalCount":100}'))
  })

  res <- hpo_search("seizure", limit = 100)

  expect_identical(nrow(biohttp::body_or_null(res)), 100L)
  expect_match(res$detail, "read 100 of at least 100", fixed = TRUE)
  expect_match(res$detail, "more than 100 terms can match", fixed = TRUE)
  expect_false(grepl("Raise", res$detail, fixed = TRUE))
})

test_that("a search that reads all its matches has no detail", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"terms":[{"id":"HP:0001519","name":"Disproportionate tall stature"}],',
      '"totalCount":1}'
    ))
  })

  res <- hpo_search("marfanoid")

  expect_identical(res$status, "ok")
  expect_null(res$detail)
})

# --- Term lookup -------------------------------------------------------------

test_that("the recorded HPO term fixture parses as expected", {
  body <- read_fixture("hpo_term_HP0001250.json")
  out <- hpo_parse_term(body)

  expect_identical(nrow(out), 1L)
  expect_identical(out$id, "HP:0001250")
  expect_identical(out$name, "Seizure")
  expect_equal(out$descendant_count, 346)
})

test_that("synonyms and xrefs are list columns", {
  # A term carries any number of each, and flattening them to one string would
  # make them unusable without re-splitting.
  body <- read_fixture("hpo_term_HP0001250.json")
  out <- hpo_parse_term(body)

  expect_type(out$synonyms, "list")
  expect_true("Epilepsy" %in% out$synonyms[[1]])
  expect_true(any(grepl("^SNOMEDCT_US:", out$xrefs[[1]])))
})

test_that("a term with no synonyms gets an empty vector, not NULL", {
  out <- hpo_parse_term(list(id = "HP:1", name = "X"))

  expect_identical(out$synonyms[[1]], character())
  expect_identical(out$xrefs[[1]], character())
})

test_that("a body with no id is NULL", {
  expect_null(hpo_parse_term(list(name = "Seizure")))
  expect_null(hpo_parse_term(list()))
})

test_that("the term id is upper-cased into the path, colon and all", {
  # JAX takes an HP id in the path directly, with the colon verbatim.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"id":"HP:0001250","name":"Seizure"}')
  })

  hpo_term("hp:0001250")

  expect_match(url, "hp/terms/HP:0001250", fixed = TRUE)
})

test_that("anything that is not an HP id never reaches the network", {
  reset_transport()
  expect_identical(hpo_term("seizure")$status, "no_data")
  expect_identical(hpo_term("HP:0001250/../../x")$status, "no_data")
  expect_identical(hpo_search("")$status, "no_data")
})

# --- One value per call ------------------------------------------------------

test_that("more than one value is refused before any request", {
  # Without the check, a vector fails with "the condition has length > 1" or an
  # httr2 error that does not say what is wrong.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("{}")
  })

  expect_error(
    hpo_term(c("HP:0001250", "HP:0001251")),
    "`id` expects one value"
  )
  expect_error(hpo_search(c("seizure", "ataxia")), "`query` expects one value")
  expect_error(hpo_gene_annotation(c(7157, 4763)), "`entrez` expects one value")
  expect_identical(calls, 0L)
})

test_that("an empty vector is no_data, not an error", {
  reset_transport()
  expect_identical(hpo_term(character())$status, "no_data")
  expect_identical(hpo_gene_annotation(character())$status, "no_data")
})
