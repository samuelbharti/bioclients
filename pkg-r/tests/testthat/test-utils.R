# --- One value, not a vector -------------------------------------------------

test_that("a vector is refused with a message that names the mistake", {
  # Without the check, a single-value client given two genes stops with "the
  # condition has length > 1", which says nothing about what went wrong.
  expect_error(clean_symbol(c("TP53", "BRCA1")), "one value, not 2")
  expect_error(clean_symbol(c("TP53", "BRCA1")), "batch function")
  expect_error(clean_accession(c("P04637", "P15056")), "one value, not 2")
})

test_that("NULL and a zero-length value are still blank, not an error", {
  expect_null(clean_symbol(NULL))
  expect_null(clean_symbol(character()))
  expect_null(clean_accession(NULL))
  expect_null(clean_accession(character()))
})

# --- UniProt accessions ------------------------------------------------------

test_that("an isoform suffix is kept", {
  # P04637-2 is isoform 2 of p53. Deleting the hyphen would make P046372,
  # which UniProt answers with a 400.
  expect_identical(clean_accession("P04637-2"), "P04637-2")
  expect_identical(clean_accession(" p04637-2 "), "P04637-2")
})

test_that("a trailing version is dropped", {
  # VEP writes the accession with its entry version, P15056.255. Deleting the
  # dot would make P15056255, which UniProt answers with a 400.
  expect_identical(clean_accession("P15056.255"), "P15056")
  expect_identical(clean_accession("P15056"), "P15056")
})

test_that("characters are never joined across a removed one", {
  # Gluing the two sides of a removed character together builds an accession
  # nobody asked for. Input like this is refused instead.
  expect_null(clean_accession("p15056/../../etc"))
  expect_null(clean_accession("P21359!bad"))
  expect_null(clean_accession("P04637-"))
  expect_null(clean_accession("///"))
})

# --- Versioned Ensembl gene ids ----------------------------------------------

test_that("a version is dropped from an Ensembl gene id and nothing else", {
  expect_identical(strip_gene_version("ENSG00000141510.17"), "ENSG00000141510")
  expect_identical(strip_gene_version("ENSG00000141510"), "ENSG00000141510")
  # Only an ENSG id loses its version. A symbol or another id keeps its dot.
  expect_identical(strip_gene_version("C9orf72.1"), "C9orf72.1")
  expect_identical(strip_gene_version("P15056.255"), "P15056.255")
  expect_identical(
    strip_gene_version(c("ENSG00000141510.17", NA)),
    c("ENSG00000141510", NA)
  )
})

# --- A page after the first that failed --------------------------------------

test_that("a later page that answers no_data is an error that names the page", {
  # biohttp calls a 404 no_data, and the first page had rows.
  res <- biohttp::status_no_data(source = "X", http = 404L, detail = "HTTP 404")
  out <- later_page_failure(res, "Some Service", "page 3 of the rows for TP53")

  expect_false(out$ok)
  expect_identical(out$status, "error")
  expect_identical(out$http, 404L)
  expect_identical(out$source, "Some Service")
  expect_null(out$data)
  expect_identical(out$detail, "page 3 of the rows for TP53 failed: HTTP 404")
})

test_that("a later page that failed any other way keeps its status and error", {
  timeout <- biohttp::envelope(
    "timeout",
    source = "X",
    http = 408L,
    error = "timed out"
  )
  out <- later_page_failure(timeout, "Some Service", "page 2")

  expect_identical(out$status, "timeout")
  expect_identical(out$http, 408L)
  expect_identical(out$error, "timed out")
  # With no detail on the response, its status says what went wrong.
  expect_identical(out$detail, "page 2 failed: timeout")

  failed <- biohttp::status_error(
    source = "X",
    http = 500L,
    error = "boom",
    detail = "HTTP 500"
  )
  out <- later_page_failure(failed, "Some Service", "page 2")
  expect_identical(out$status, "error")
  expect_identical(out$error, "boom")
  expect_identical(out$detail, "page 2 failed: HTTP 500")
})

test_that("a later page that was rate limited keeps its retry_after", {
  # The wait the service asked for goes with the failure, so a caller can
  # still honour it.
  limited <- biohttp::envelope("rate_limited", source = "X", http = 429L)
  limited$retry_after <- 12
  out <- later_page_failure(limited, "Some Service", "page 2")

  expect_identical(out$status, "rate_limited")
  expect_identical(out$retry_after, 12)
  expect_identical(out$detail, "page 2 failed: rate_limited")
})
