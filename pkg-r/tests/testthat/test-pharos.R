# --- The recorded fixture ---------------------------------------------------

test_that("the recorded Pharos fixture parses to the TDL", {
  body <- read_fixture("pharos_nf1.json")
  out <- pharos_parse_targets(body, "NF1")

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 1L)
  expect_identical(out$symbol, "NF1")
  expect_identical(out$tdl, "Tbio")
  expect_identical(out$source_url, "https://pharos.nih.gov/targets/NF1")
})

# --- The TDL stays a category -----------------------------------------------

test_that("no numeric score column is returned", {
  body <- read_fixture("pharos_nf1.json")
  out <- pharos_parse_targets(body, "NF1")

  expect_false("score" %in% names(out))
  expect_identical(names(out), c("symbol", "tdl", "source_url", "n_targets"))
})

test_that("the first three columns keep their place", {
  # Code that reads the table by position relies on symbol, tdl and
  # source_url being first. n_targets comes after them.
  body <- read_fixture("pharos_hla_a.json")
  out <- pharos_parse_targets(body, c("HLA-A", "NOSUCHGENE"))

  expect_identical(names(out)[1:3], c("symbol", "tdl", "source_url"))
  expect_identical(names(out)[ncol(out)], "n_targets")
})

test_that("the recognized levels are the four IDG ones", {
  expect_identical(PHAROS_TDL_LEVELS, c("Tclin", "Tchem", "Tbio", "Tdark"))
})

# --- A symbol that names several targets -------------------------------------

test_that("a symbol with several targets reports its highest level", {
  # HLA-A names 21 targets in Pharos, one per allele protein. The first one
  # listed is Tdark and one of the others is Tclin.
  body <- read_fixture("pharos_hla_a.json")
  out <- pharos_parse_targets(body, "HLA-A")

  expect_identical(nrow(out), 1L)
  expect_identical(out$tdl, "Tclin")
  expect_identical(out$n_targets, 21L)
})

test_that("the highest level follows the IDG order, not the response order", {
  target <- function(sym, tdl) list(sym = sym, tdl = tdl)
  body <- list(
    data = list(
      targets = list(
        targets = list(
          target("A", "Tdark"),
          target("A", "Tbio"),
          target("B", "Tbio"),
          target("A", "Tchem"),
          target("B", "Tsomethingnew")
        )
      )
    )
  )
  out <- pharos_parse_targets(body, c("A", "B"))

  expect_identical(out$tdl, c("Tchem", "Tbio"))
  expect_identical(out$n_targets, c(3L, 2L))
})

test_that("n_targets is 1 for one target and 0 for a symbol Pharos lacks", {
  body <- read_fixture("pharos_nf1.json")
  out <- pharos_parse_targets(body, c("NF1", "NOSUCHGENE"))

  expect_identical(out$tdl, c("Tbio", NA))
  expect_identical(out$n_targets, c(1L, 0L))
})

# --- Unknown values ----------------------------------------------------------

test_that("a TDL Pharos does not recognize becomes NA", {
  # Passing an unexpected string through would let a caller branch on something
  # this package has never seen and cannot describe.
  body <- list(
    data = list(
      targets = list(
        targets = list(
          list(sym = "NF1", tdl = "Tsomethingnew")
        )
      )
    )
  )
  expect_true(is.na(pharos_parse_targets(body, "NF1")$tdl))
})

test_that("a gene Pharos does not return is NA with no url", {
  body <- list(data = list(targets = list(targets = list())))
  out <- pharos_parse_targets(body, "NOSUCHGENE")

  expect_identical(nrow(out), 1L)
  expect_true(is.na(out$tdl))
  expect_true(is.na(out$source_url))
})

# --- Order and alignment -----------------------------------------------------

test_that("rows come back in input order regardless of response order", {
  body <- list(
    data = list(
      targets = list(
        targets = list(
          list(sym = "EGFR", tdl = "Tclin"),
          list(sym = "NF1", tdl = "Tbio")
        )
      )
    )
  )
  out <- pharos_parse_targets(body, c("NF1", "EGFR"))

  expect_identical(out$symbol, c("NF1", "EGFR"))
  expect_identical(out$tdl, c("Tbio", "Tclin"))
})

# --- The client half ---------------------------------------------------------

test_that("pharos_targets sends the whole list in one request", {
  reset_transport()
  calls <- 0L
  sent <- NULL
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    sent <<- req$body$data$variables$syms
    mock_json('{"data":{"targets":{"targets":[]}}}')
  })

  pharos_targets(c("NF1", "EGFR", "BRAF"))

  expect_identical(calls, 1L)
  expect_length(sent, 3)
})

test_that("pharos_target returns an ok envelope carrying the table", {
  reset_transport()
  fixture <- paste(
    readLines(testthat::test_path("fixtures", "pharos_nf1.json"), warn = FALSE),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- pharos_target("NF1")

  expect_true(res$ok)
  expect_identical(res$source, "Pharos")
  expect_identical(biohttp::body_or_null(res)$tdl, "Tbio")
})

test_that("a blank symbol is no_data and never reaches the network", {
  reset_transport()
  expect_identical(pharos_target("")$status, "no_data")
})

# --- More than ten targets ---------------------------------------------------

# A mock that answers like the live Pharos: `count` is every target the symbols
# name, and the list holds only the first `top` of them, or 10 when `top` is not
# sent. One symbol can name more than one target (CDKN2A names two), so the
# list can be longer than the symbols.
pharos_top_mock <- function(targets, seen) {
  function(req) {
    top <- req$body$data$variables$top %||% 10L
    seen$tops <- c(seen$tops, top)
    shown <- utils::head(targets, top)
    body <- list(
      data = list(
        targets = list(
          count = length(targets),
          targets = lapply(shown, function(sym) list(sym = sym, tdl = "Tbio"))
        )
      )
    )
    mock_json(jsonlite::toJSON(body, auto_unbox = TRUE))
  }
}

test_that("every symbol gets its TDL when there are more than ten", {
  # Without `top`, Pharos sends its first 10 targets and drops the rest with no
  # sign, so the last symbols would come back NA. The target order is the one
  # Pharos returns for these 14 symbols.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  symbols <- c(
    "NF1",
    "BRAF",
    "KRAS",
    "PTEN",
    "RB1",
    "APC",
    "BRCA1",
    "BRCA2",
    "ATM",
    "CDKN2A",
    "TP53",
    "EGFR",
    "MYC",
    "ERBB2"
  )
  targets <- c(
    "BRAF",
    "APC",
    "RB1",
    "BRCA2",
    "ATM",
    "NF1",
    "CDKN2A",
    "CDKN2A",
    "KRAS",
    "PTEN",
    "BRCA1",
    "EGFR",
    "MYC",
    "ERBB2",
    "TP53"
  )
  httr2::local_mocked_responses(pharos_top_mock(targets, seen))

  res <- pharos_targets(symbols)

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$symbol, symbols)
  expect_false(anyNA(out$tdl))
})

test_that("a second request reads the rest when count says there are more", {
  # Here one symbol names five targets, so twice the symbol count is not enough
  # and B is cut off the first page.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    pharos_top_mock(c("A", "A", "A", "A", "A", "B"), seen)
  )

  out <- biohttp::body_or_null(pharos_targets(c("A", "B")))

  expect_identical(seen$tops, c(4L, 6L))
  expect_identical(out$tdl, c("Tbio", "Tbio"))
})
