# --- The recorded fixture ---------------------------------------------------

# diseases_nf1.json is the Textmining reply for DOID:8712, neurofibromatosis,
# asked with limit = 4. diseases_cancer_knowledge.json is the Knowledge reply
# for DOID:162, cancer, cut down to the rows of five genes.

test_that("the recorded DISEASES fixture parses as expected", {
  body <- read_fixture("diseases_nf1.json")
  out <- diseases_parse_channel(body, "Textmining")

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 4L)
  expect_identical(out$symbol[1], "NF1")
  expect_equal(out$score[1], 4.0)
  expect_identical(out$channel[1], "Textmining")
})

test_that("the Ensembl protein key is kept as the row's grounding", {
  # It is the only identifier the response carries for an association.
  body <- read_fixture("diseases_nf1.json")
  out <- diseases_parse_channel(body, "Textmining")

  expect_identical(out$protein[1], "ENSP00000351015")
})

# --- Trap: the data is one level down ----------------------------------------

test_that("the associations are read from the first array element", {
  # The body is a JSON array. Element one is the map of associations, element
  # two is true or false. Treating the top level as the record list finds two
  # things, neither an association, and reports zero genes for every disease
  # without failing.
  body <- read_fixture("diseases_nf1.json")

  expect_length(body, 2)
  expect_type(body[[2]], "logical")
  expect_identical(nrow(diseases_parse_channel(body)), 4L)
})

# --- Repeated rows -----------------------------------------------------------

test_that("the rows of one protein collapse to its highest score", {
  # The Knowledge channel sends a row per source, under the same protein key.
  # CCND1 has a MedlinePlus row at 5 and a UniProtKB-KW row at 4, and KRT14
  # has three AmyCo rows at 4, 3 and 3. Eleven rows are five genes.
  body <- read_fixture("diseases_cancer_knowledge.json")
  expect_length(body[[1]], 11)
  expect_identical(sum(duplicated(names(body[[1]]))), 6L)

  out <- diseases_parse_channel(body, "Knowledge")

  expect_identical(out$symbol, c("ABCB7", "CCND1", "IRF1", "PHOX2B", "KRT14"))
  expect_identical(out$score, c(5, 5, 5, 5, 4))
  expect_identical(
    out$protein,
    c(
      "ENSP00000253577",
      "ENSP00000227507",
      "ENSP00000245414",
      "ENSP00000226382",
      "ENSP00000167586"
    )
  )
})

test_that("sources lists the sources behind a gene, each one once", {
  body <- read_fixture("diseases_cancer_knowledge.json")
  out <- diseases_parse_channel(body, "Knowledge")

  expect_identical(
    out$sources,
    c(
      "MedlinePlus",
      "MedlinePlus, UniProtKB-KW",
      "MedlinePlus, UniProtKB-KW",
      "MedlinePlus",
      "AmyCo"
    )
  )
})

test_that("sources is NA for the text-mined channel, which names none", {
  body <- read_fixture("diseases_nf1.json")
  out <- diseases_parse_channel(body, "Textmining")

  expect_identical(out$sources, rep(NA_character_, 4L))
})

test_that("the best row wins when a lower score comes first", {
  body <- list(
    list(
      ENSP1 = list(name = "A", score = 2, source = "X"),
      ENSP2 = list(name = "B", score = 3, source = "Y"),
      ENSP1 = list(name = "A", score = 4, source = "Z")
    ),
    FALSE
  )
  out <- diseases_parse_channel(body)

  expect_identical(out$symbol, c("A", "B"))
  expect_identical(out$score, c(4, 3))
  expect_identical(out$sources, c("X, Z", "Y"))
})

test_that("an empty first element is NULL", {
  expect_null(diseases_parse_channel(list(list(), list())))
  expect_null(diseases_parse_channel(list()))
})

# --- Column types ------------------------------------------------------------

test_that("the columns carry no names from the protein-keyed map", {
  # The map is keyed by ENSP, so vapply over it names every column. A named
  # numeric breaks equality against a plain one in whatever joins the result
  # later.
  body <- read_fixture("diseases_nf1.json")
  out <- diseases_parse_channel(body, "Knowledge")

  expect_null(names(out$score))
  expect_null(names(out$symbol))
  expect_null(names(out$sources))
  expect_identical(out$score, c(4.0, 3.674006, 3.205857, 2.970827))
})

test_that("a row with no symbol or no usable score is dropped silently", {
  # A dropped row should not also emit a bare coercion warning naming neither
  # the field nor the service.
  body <- list(list(
    ENSP1 = list(name = "NF1", score = 5),
    ENSP2 = list(name = "", score = 3),
    ENSP3 = list(name = "TP53", score = NULL),
    ENSP4 = list(name = "BRCA1", score = "not a number")
  ))

  expect_silent(out <- diseases_parse_channel(body))
  expect_identical(out$symbol, "NF1")
})

# --- Merging channels --------------------------------------------------------

test_that("the strongest score per gene wins and names its channel", {
  knowledge <- diseases_parse_channel(
    list(list(E1 = list(name = "NF1", score = 5))),
    "Knowledge"
  )
  textmining <- diseases_parse_channel(
    list(list(
      E1 = list(name = "NF1", score = 2),
      E2 = list(name = "TP53", score = 4)
    )),
    "Textmining"
  )
  out <- diseases_merge_channels(list(knowledge, textmining))

  expect_identical(out$symbol, c("NF1", "TP53"))
  expect_equal(out$score, c(5, 4))
  expect_identical(out$channel, c("Knowledge", "Textmining"))
})

test_that("merging ignores NULL and empty channels", {
  one <- diseases_parse_channel(list(list(E1 = list(name = "NF1", score = 5))))

  expect_identical(nrow(diseases_merge_channels(list(one, NULL))), 1L)
  expect_null(diseases_merge_channels(list(NULL, NULL)))
  expect_null(diseases_merge_channels(list()))
})

test_that("the result is ordered by score, highest first", {
  tbl <- diseases_parse_channel(list(list(
    E1 = list(name = "A", score = 1),
    E2 = list(name = "B", score = 9),
    E3 = list(name = "C", score = 5)
  )))
  expect_identical(diseases_merge_channels(list(tbl))$symbol, c("B", "C", "A"))
})

# --- The client half ---------------------------------------------------------

test_that("the query carries the Disease Ontology and human type codes", {
  # type1 = -26 selects a Disease Ontology term and type2 = 9606 selects human.
  # Both are positional magic numbers, so getting either wrong returns a
  # well-formed answer about something else.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json("[{},false]")
  })

  diseases_channel("DOID:0060293", "Knowledge")

  expect_match(url, "type1=-26", fixed = TRUE)
  expect_match(url, "type2=9606", fixed = TRUE)
  expect_match(url, "id1=DOID", fixed = TRUE)
  expect_match(url, "/Knowledge", fixed = TRUE)
})

test_that("the channel is checked before it goes into the path", {
  reset_transport()
  expect_error(diseases_channel("DOID:1", "Experiments"))
})

test_that("both channels are queried for a combined lookup", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('[{"E1":{"name":"NF1","score":5}},false]')
  })

  out <- biohttp::body_or_null(diseases_gene_associations("DOID:0060293"))

  expect_length(urls, 2)
  expect_true(any(grepl("/Knowledge", urls, fixed = TRUE)))
  expect_true(any(grepl("/Textmining", urls, fixed = TRUE)))
  expect_identical(out$symbol, "NF1")
})

test_that("a failed channel fails the combined call", {
  # A combined score missing the curated channel would look like a weaker
  # association.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("Textmining", req$url, fixed = TRUE)) {
      return(mock_json("boom", status = 500L))
    }
    mock_json('[{"E1":{"name":"NF1","score":5}},false]')
  })

  expect_false(isTRUE(diseases_gene_associations("DOID:0060293")$ok))
})

test_that("a blank DOID never reaches the network", {
  reset_transport()
  expect_identical(diseases_channel("")$status, "no_data")
  expect_identical(diseases_channel("   ")$status, "no_data")
  expect_identical(diseases_gene_associations(NULL)$status, "no_data")
})

# --- A list cut at the limit -------------------------------------------------

test_that("a list cut at the limit stays ok and says so in detail", {
  # Element two of the body is true when DISEASES has more rows than `limit`.
  # The recorded reply was asked with limit = 4 and has more.
  reset_transport()
  fixture <- read_fixture_text("diseases_nf1.json")
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- diseases_channel("DOID:8712", "Textmining", limit = 4)

  expect_identical(res$status, "ok")
  expect_identical(nrow(biohttp::body_or_null(res)), 4L)
  expect_match(res$detail, "Textmining", fixed = TRUE)
  expect_match(res$detail, "cut at the limit of 4 rows", fixed = TRUE)
  expect_match(res$detail, "`limit`", fixed = TRUE)
})

test_that("a complete list has no detail", {
  reset_transport()
  fixture <- read_fixture_text("diseases_cancer_knowledge.json")
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- diseases_channel("DOID:162", "Knowledge", limit = 2000)

  expect_identical(res$status, "ok")
  expect_null(res$detail)
  expect_identical(nrow(biohttp::body_or_null(res)), 5L)
})

test_that("the combined call names the channel that was cut", {
  reset_transport()
  cut <- read_fixture_text("diseases_nf1.json")
  whole <- read_fixture_text("diseases_cancer_knowledge.json")
  httr2::local_mocked_responses(function(req) {
    mock_json(if (grepl("/Textmining", req$url, fixed = TRUE)) cut else whole)
  })

  res <- diseases_gene_associations("DOID:162", limit = 4)

  expect_identical(res$status, "ok")
  expect_identical(nrow(biohttp::body_or_null(res)), 9L)
  expect_match(res$detail, "Textmining", fixed = TRUE)
  expect_false(grepl("Knowledge", res$detail, fixed = TRUE))
  expect_match(res$detail, "cut at the limit of 4 rows", fixed = TRUE)
})

test_that("the combined call has no detail when neither channel was cut", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('[{"E1":{"name":"NF1","score":5}},false]')
  })

  expect_null(diseases_gene_associations("DOID:8712")$detail)
})

# --- The id ------------------------------------------------------------------

test_that("a lower-case prefix and spaces around the id are fixed", {
  # DISEASES matches the id as written. It has nothing for doid:162 or for
  # "DOID:162 ", and answers both with an empty list and no error.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('[{"E1":{"name":"NF1","score":5}},false]')
  })

  diseases_channel(" doid:162 ", "Knowledge")
  reset_transport()
  res <- diseases_gene_associations("doid:162")

  expect_length(urls, 3)
  expect_match(urls, "id1=DOID%3A162&", fixed = TRUE, all = TRUE)
  expect_match(
    biohttp::body_or_null(res)$source_url,
    "id1=DOID%3A162",
    fixed = TRUE
  )
})

test_that("two ids are refused before any request", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("[{},false]")
  })

  expect_error(
    diseases_channel(c("DOID:162", "DOID:1612")),
    "`doid` expects one value, not 2"
  )
  expect_error(
    diseases_gene_associations(c("DOID:162", "DOID:1612")),
    "`doid` expects one value, not 2"
  )
  expect_identical(calls, 0L)
})
