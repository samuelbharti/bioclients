# --- The recorded fixture ---------------------------------------------------

test_that("the recorded AlphaFold fixture parses to the model metadata", {
  body <- read_fixture("alphafold_p15056.json")
  out <- alphafold_parse_model(body, "P15056")

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 1L)
  expect_identical(out$accession, "P15056")
  expect_match(out$pdb_url, "AF-P15056-F1")
  expect_equal(out$version, 6)
  expect_equal(out$mean_plddt, 66.38)
  expect_identical(out$source_url, "https://alphafold.ebi.ac.uk/entry/P15056")
})

# --- The one-element array ---------------------------------------------------

test_that("the response is read as an array, which is what it is", {
  # AlphaFold returns a JSON array of model records even for a single
  # accession. Reading it as an object yields NULL for every field while still
  # looking like a successful parse.
  body <- read_fixture("alphafold_p15056.json")
  expect_true(is.null(names(body)))
  expect_false(is.na(alphafold_parse_model(body, "P15056")$pdb_url))
})

test_that("an already-unwrapped record still parses", {
  body <- list(pdbUrl = "https://example.org/x.pdb", latestVersion = 4)
  out <- alphafold_parse_model(body, "P00000")

  expect_identical(out$pdb_url, "https://example.org/x.pdb")
  expect_equal(out$version, 4)
})

test_that("no model parses to NULL", {
  expect_null(alphafold_parse_model(list(), "P00000"))
  expect_null(alphafold_parse_model(list(list(latestVersion = 1)), "P00000"))
})

# --- The client half ---------------------------------------------------------

test_that("alphafold_model returns an ok envelope carrying the table", {
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "alphafold_p15056.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- alphafold_model("P15056")

  expect_true(res$ok)
  expect_identical(res$source, "AlphaFold")
  expect_equal(biohttp::body_or_null(res)$mean_plddt, 66.38)
})

test_that("the metadata lookup downloads no coordinates", {
  # A caller asking whether a model exists should not have to pull a
  # multi-megabyte structure file to find out. The call makes one request, to
  # the prediction endpoint.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('[{"pdbUrl":"https://example.org/x.pdb","latestVersion":1}]')
  })

  alphafold_model("P15056")

  expect_length(urls, 1)
  expect_match(urls[1], "api/prediction")
  expect_false(grepl("\\.pdb$", urls[1]))
})

test_that("an accession is checked before it reaches the url path", {
  # A path-like value is refused, not stripped and joined into an accession
  # nobody asked for. A lower-case accession is upper-cased.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('[{"pdbUrl":"https://example.org/x.pdb"}]')
  })

  expect_identical(alphafold_model("p15056/../../etc")$status, "no_data")
  expect_length(urls, 0)

  alphafold_model("p15056")

  expect_match(urls[1], "/P15056$")
})

test_that("a blank accession is no_data and never reaches the network", {
  reset_transport()
  expect_identical(alphafold_model("")$status, "no_data")
  expect_identical(alphafold_model("///")$status, "no_data")
})

# --- One record per isoform ---------------------------------------------------
# The API answers a canonical accession with one record per isoform that has a
# model. The canonical record is one of them only when it has a model itself.

test_that("the record of the accession asked for is the one returned", {
  body <- read_fixture("alphafold_p04637.json")

  canonical <- alphafold_parse_model(body, "P04637")
  isoform <- alphafold_parse_model(body, "P04637-2")

  expect_match(canonical$pdb_url, "AF-P04637-F1", fixed = TRUE)
  expect_identical(canonical$uniprot_accession, "P04637")
  expect_equal(canonical$sequence_length, 393)
  expect_match(isoform$pdb_url, "AF-P04637-2-F1", fixed = TRUE)
  expect_identical(isoform$uniprot_accession, "P04637-2")
  expect_equal(isoform$sequence_length, 341)
  expect_equal(isoform$mean_plddt, 76.94)
})

test_that("an isoform model is not returned for the canonical accession", {
  # P21359 is 2839 residues and has no model. Its isoforms 3, 4 and 5 do.
  body <- read_fixture("alphafold_p21359.json")

  expect_null(alphafold_parse_model(body, "P21359"))
  expect_equal(alphafold_parse_model(body, "P21359-4")$sequence_length, 1598)
})

test_that("the recorded model carries its accession and its length", {
  out <- alphafold_parse_model(read_fixture("alphafold_p15056.json"), "P15056")

  expect_identical(out$uniprot_accession, "P15056")
  expect_equal(out$sequence_length, 766)
})

test_that("a record with no accession or sequence gives NA in the new columns", {
  body <- list(pdbUrl = "https://example.org/x.pdb", latestVersion = 4)
  out <- alphafold_parse_model(body, "P00000")

  expect_identical(out$uniprot_accession, NA_character_)
  expect_identical(out$sequence_length, NA_real_)
})

test_that("the length is read from the residue range when no sequence is sent", {
  body <- list(list(
    pdbUrl = "https://example.org/x.pdb",
    uniprotAccession = "P00000",
    sequenceStart = 1,
    sequenceEnd = 120
  ))

  expect_equal(alphafold_parse_model(body, "P00000")$sequence_length, 120)
})

test_that("a canonical accession with isoform models only is no_data", {
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "alphafold_p21359.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- alphafold_model("P21359")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "no AlphaFold model for P21359", fixed = TRUE)
  # The isoforms that do have a model are named, so the caller can ask for one.
  expect_match(
    res$detail,
    "Isoforms with a model: P21359-5, P21359-4, P21359-3",
    fixed = TRUE
  )
})

test_that("an isoform accession returns the model of that isoform", {
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "alphafold_p21359.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- alphafold_model("P21359-3")

  expect_true(res$ok)
  expect_identical(res$data$accession, "P21359-3")
  expect_identical(res$data$uniprot_accession, "P21359-3")
  expect_match(res$data$pdb_url, "AF-P21359-3-F1", fixed = TRUE)
  expect_equal(res$data$sequence_length, 551)
})
