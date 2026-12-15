# --- The ported fixture, which has to pass unchanged -------------------------

test_that("the ported MyVariant batch fixture parses as expected", {
  body <- read_fixture("myvariant_batch.json")
  ids <- vapply(body, function(record) record$query, character(1))
  out <- myvariant_parse_batch(body, ids)

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), length(ids))
  expect_identical(out$id[1], "chr17:g.7676154G>C")
  expect_identical(out$gene[1], "TP53")
})

# --- Trap one: CADD's rankscore key ------------------------------------------

test_that("CADD is read from raw_rankscore, which is the only key there is", {
  # Every other dbNSFP predictor is <name>.rankscore. CADD is
  # cadd.raw_rankscore, and there is no plain cadd.rankscore. Following the
  # pattern gives NA for CADD on every variant, forever, with no error.
  body <- read_fixture("myvariant_batch.json")
  raw <- body[[1]]$dbnsfp$cadd

  expect_true("raw_rankscore" %in% names(raw))
  expect_false("rankscore" %in% names(raw))

  out <- myvariant_parse_batch(body, body[[1]]$query)
  expect_equal(out$cadd[1], raw$raw_rankscore)
  expect_false(is.na(out$cadd[1]))
})

test_that("the other predictors do use plain rankscore", {
  # The asymmetry is real, not a mistake in the parser.
  record <- list(
    dbnsfp = list(
      clinpred = list(rankscore = 0.5),
      revel = list(rankscore = 0.6),
      alphamissense = list(rankscore = 0.7),
      cadd = list(raw_rankscore = 0.8)
    )
  )
  out <- myvariant_parse_record(record)

  expect_equal(out$clinpred, 0.5)
  expect_equal(out$revel, 0.6)
  expect_equal(out$alphamissense, 0.7)
  expect_equal(out$cadd, 0.8)
})

# --- Trap two: assembly=hg38 -------------------------------------------------

test_that("assembly=hg38 is always sent", {
  # Omit it and MyVariant answers 200 with notfound for every GRCh38 variant.
  # Nothing errors and nothing warns; a whole cohort simply disappears.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json("[]")
  })

  myvariant_variants("chr17:g.7676154G>C")

  expect_match(urls[1], "assembly=hg38", fixed = TRUE)
})

test_that("notfound is no_data for that row, not an error for the call", {
  # MyVariant reports an unknown variant as 200 + notfound. That is the source
  # saying it has nothing, which is different from the call failing.
  body <- list(
    list(query = "chr1:g.1A>T", notfound = TRUE),
    list(query = "chr2:g.2C>G", dbnsfp = list(genename = list("BRCA2")))
  )
  out <- myvariant_parse_batch(body, c("chr1:g.1A>T", "chr2:g.2C>G"))

  expect_identical(nrow(out), 2L)
  expect_true(is.na(out$gene[1]))
  expect_identical(out$gene[2], "BRCA2")
})

test_that("a variant absent from the response keeps its row", {
  # Dropping it would shift every row after it onto the wrong variant.
  body <- list(list(query = "chr2:g.2C>G", dbnsfp = list(genename = list("X"))))
  out <- myvariant_parse_batch(body, c("chr1:g.1A>T", "chr2:g.2C>G"))

  expect_identical(out$id, c("chr1:g.1A>T", "chr2:g.2C>G"))
  expect_true(is.na(out$gene[1]))
})

# --- The verified batch cap --------------------------------------------------

test_that("the cap matches the verified limit", {
  expect_identical(MYVARIANT_BATCH, 1000L)
})

# A mock that answers each batch POST with one record per id it was sent,
# echoing the id as `query` the way MyVariant does. `fail_when` makes a chunk
# fail.
myvariant_chunk_mock <- function(seen, fail_when = function(ids) FALSE) {
  function(req) {
    ids <- strsplit(req$body$data$ids, ",", fixed = TRUE)[[1]]
    seen$calls <- c(seen$calls, list(ids))
    if (isTRUE(fail_when(ids))) {
      return(httr2::response(status_code = 503))
    }
    records <- lapply(ids, function(id) {
      list(query = id, dbnsfp = list(genename = list(paste0("g_", id))))
    })
    mock_json(jsonlite::toJSON(records, auto_unbox = TRUE))
  }
}

test_that("more than 1000 ids is split into requests of at most 1000", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(myvariant_chunk_mock(seen))
  ids <- paste0("chr1:g.", seq_len(MYVARIANT_BATCH + 1L), "A>T")

  res <- myvariant_variants(ids)

  expect_true(res$ok)
  expect_identical(lengths(seen$calls), c(1000L, 1L))
  out <- biohttp::body_or_null(res)
  expect_identical(out$id, ids)
  expect_identical(out$gene, paste0("g_", ids))
})

test_that("chunks merge back in input order", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(myvariant_chunk_mock(seen))
  ids <- c("chr1:g.1A>T", "chr2:g.2A>T", "chr3:g.3A>T", "chr4:g.4A>T", "c5")

  out <- biohttp::body_or_null(myvariant_variants(ids, chunk_size = 2))

  expect_length(seen$calls, 3)
  expect_identical(out$id, ids)
  expect_identical(out$gene, paste0("g_", ids))
})

test_that("a failed chunk becomes NA rows and says so", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(myvariant_chunk_mock(
    seen,
    fail_when = function(ids) "c3" %in% ids
  ))

  res <- myvariant_variants(c("c1", "c2", "c3"), chunk_size = 2, max_tries = 1)

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$gene, c("g_c1", "g_c2", NA))
  expect_match(res$detail, "1 of 2 requests failed")
  # The status column is what tells the failed chunk from a miss.
  expect_identical(out$status[1:2], c("ok", "ok"))
  expect_false(out$status[[3]] == "ok")
})

test_that("chunk_size outside 1 to 1000 is refused", {
  reset_transport()
  expect_error(
    myvariant_variants("chr1:g.1A>T", chunk_size = 1001),
    "chunk_size"
  )
  expect_error(myvariant_variants("chr1:g.1A>T", chunk_size = 0), "chunk_size")
})

test_that("a blank id keeps its row, so later rows stay aligned", {
  # Dropping the NA and the "" used to give 2 rows for 4 inputs.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(myvariant_chunk_mock(seen))
  ids <- c("chr17:g.7676154G>C", NA, "", "chr7:g.140753336A>T")

  out <- biohttp::body_or_null(myvariant_variants(ids))

  # Only the usable ids are sent.
  expect_identical(seen$calls[[1]], ids[c(1, 4)])
  expect_identical(nrow(out), 4L)
  expect_identical(out$id, ids)
  expect_identical(
    out$gene,
    c("g_chr17:g.7676154G>C", NA, NA, "g_chr7:g.140753336A>T")
  )
  expect_identical(out$status, c("ok", "no_data", "no_data", "ok"))
})

# --- Id building -------------------------------------------------------------

test_that("an SNV becomes a substitution id", {
  expect_identical(myvariant_id("17", 7676154, "G", "C"), "chr17:g.7676154G>C")
  expect_identical(
    myvariant_id("chr17", 7676154, "G", "C"),
    "chr17:g.7676154G>C"
  )
})

test_that("a deletion and an insertion get their own forms", {
  expect_identical(myvariant_id("1", 100, "AT", "A"), "chr1:g.101del")
  expect_identical(myvariant_id("1", 100, "ATTG", "A"), "chr1:g.101_103del")
  expect_identical(myvariant_id("1", 100, "A", "AT"), "chr1:g.100_101insT")
})

test_that("a 1-bp deletion is written the way MyVariant indexes it", {
  # A live call found chr13:g.32340301del and gave notfound for
  # chr13:g.32340301_32340301del, so the range form lost every 1-bp deletion.
  expect_identical(
    myvariant_id("13", 32340300, "GT", "G"),
    "chr13:g.32340301del"
  )
})

test_that("myvariant_id builds one id per row for a batch", {
  expect_identical(
    myvariant_id(c("1", "2"), c(100, 200), c("A", "C"), c("T", "G")),
    c("chr1:g.100A>T", "chr2:g.200C>G")
  )
  expect_identical(
    myvariant_id("1", c(100, 200, 300), c("A", "AT", "A"), c("T", "A", "AT")),
    c("chr1:g.100A>T", "chr1:g.201del", "chr1:g.300_301insT")
  )
})

test_that("a row with a missing part gets an NA id", {
  expect_identical(
    myvariant_id(c("1", "2"), c(100, NA), c("A", "C"), c("T", "G")),
    c("chr1:g.100A>T", NA)
  )
})

test_that("parts of different lengths are refused", {
  expect_error(
    myvariant_id(c("1", "2"), c(1, 2, 3), "A", "T"),
    "same length"
  )
})

# --- Field shapes ------------------------------------------------------------

test_that("a per-transcript genename array reduces to one symbol", {
  record <- list(dbnsfp = list(genename = list("TP53", "TP53", "TP53")))
  expect_identical(myvariant_parse_record(record)$gene, "TP53")
})

test_that("clinvar significance reads both the list and the scalar shape", {
  many <- list(
    clinvar = list(
      rcv = list(
        list(clinical_significance = "Benign"),
        list(clinical_significance = "Pathogenic")
      )
    )
  )
  one <- list(clinvar = list(rcv = list(clinical_significance = "Pathogenic")))

  expect_identical(myvariant_parse_record(many)$clinvar_sig, "Benign")
  expect_identical(myvariant_parse_record(one)$clinvar_sig, "Pathogenic")
})

# --- The client half ---------------------------------------------------------

test_that("no ids is no_data and never reaches the network", {
  reset_transport()
  expect_identical(myvariant_variants(character())$status, "no_data")
  expect_identical(myvariant_variants(NULL)$status, "no_data")
})
