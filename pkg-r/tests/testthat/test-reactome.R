# --- The recorded fixtures --------------------------------------------------

test_that("the recorded Reactome fixture parses as expected", {
  body <- read_fixture("reactome_nf1.json")
  out <- reactome_parse_pathways(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$pathway_id[1], "R-HSA-5658442")
  expect_identical(out$name[1], "Regulation of RAS by GAPs")
  expect_match(out$source_url[1], "R-HSA-5658442", fixed = TRUE)
})

test_that("the second recorded fixture parses too", {
  out <- reactome_parse_pathways(read_fixture("reactome_ttn.json"))

  expect_s3_class(out, "tbl_df")
  expect_true(all(grepl("^R-HSA-", out$pathway_id)))
})

# --- Trap: the response is a bare array --------------------------------------

test_that("the pathways are read from the top level", {
  # Reactome answers with a JSON array, not an object wrapping one. A parser
  # reaching for a results or pathways key finds nothing and reports every gene
  # as having no pathways.
  body <- read_fixture("reactome_nf1.json")

  expect_null(names(body))
  expect_true(length(body) > 1)
  expect_identical(nrow(reactome_parse_pathways(body)), length(body))
})

test_that("the empty fixture is NULL, not an error", {
  expect_null(reactome_parse_pathways(read_fixture("reactome_empty.json")))
  expect_null(reactome_parse_pathways(list()))
  expect_null(reactome_parse_pathways(NULL))
})

test_that("a record with no stable id is dropped", {
  body <- list(
    list(displayName = "no id here"),
    list(stId = "R-HSA-1", displayName = "real")
  )
  expect_identical(reactome_parse_pathways(body)$pathway_id, "R-HSA-1")
})

# --- The disease flag --------------------------------------------------------

test_that("isInDisease is carried through as a logical", {
  # It is Reactome's flag on the pathway. The flag is reported, and no pathway
  # is filtered out.
  body <- list(
    list(stId = "R-HSA-1", displayName = "a", isInDisease = TRUE),
    list(stId = "R-HSA-2", displayName = "b", isInDisease = FALSE),
    list(stId = "R-HSA-3", displayName = "c")
  )
  out <- reactome_parse_pathways(body)

  expect_type(out$in_disease, "logical")
  expect_identical(out$in_disease, c(TRUE, FALSE, FALSE))
})

test_that("no pathway is filtered out of the result", {
  body <- read_fixture("reactome_nf1.json")
  expect_identical(nrow(reactome_parse_pathways(body)), length(body))
})

# --- The client half ---------------------------------------------------------

# Reactome holds no HGNC cross-references, so data/mapping/HGNC answers 404
# for every symbol. The GeneCards cross-reference holds the approved symbol.

# A mocked Reactome that knows the paths in `known` and answers 404 for the
# rest, as the service does. `seen` collects the requested urls.
mock_reactome <- function(known, seen) {
  function(req) {
    seen$urls <- c(seen$urls, req$url)
    hit <- vapply(known, grepl, logical(1), x = req$url, fixed = TRUE)
    if (!any(hit)) {
      return(httr2::response(status_code = 404L))
    }
    mock_json('[{"stId":"R-HSA-1","displayName":"x"}]')
  }
}

test_that("a gene symbol goes to the GeneCards mapping", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome("/GeneCards/NF1/", seen))

  res <- reactome_pathways("NF1")

  expect_true(res$ok)
  expect_null(res$detail)
  expect_length(seen$urls, 1)
  expect_match(seen$urls, "data/mapping/GeneCards/NF1/pathways", fixed = TRUE)
  expect_match(seen$urls, "species=9606", fixed = TRUE)
})

test_that("a symbol with lower-case letters is sent as written", {
  # The mapping is case-sensitive. C2ORF49 is a 404 and C2orf49 is the gene.
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "reactome_c2orf49.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("/GeneCards/C2orf49/", req$url, fixed = TRUE)) {
      return(mock_json(fixture))
    }
    httr2::response(status_code = 404L)
  })

  res <- reactome_pathways("C2orf49")

  expect_true(res$ok)
  expect_identical(res$data$pathway_id, "R-HSA-6784531")
  expect_length(urls, 1)
})

test_that("a symbol typed in lower case is asked again in upper case", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome("/GeneCards/NF1/", seen))

  res <- reactome_pathways("nf1")

  expect_true(res$ok)
  expect_length(seen$urls, 2)
  expect_match(seen$urls[1], "/GeneCards/nf1/", fixed = TRUE)
  expect_match(seen$urls[2], "/GeneCards/NF1/", fixed = TRUE)
})

test_that("an orf symbol in upper or lower case is asked with a lower-case orf", {
  # Other sources write C2ORF49. Reactome knows C2orf49 only.
  for (typed in c("C2ORF49", "c2orf49")) {
    reset_transport()
    seen <- new.env()
    httr2::local_mocked_responses(mock_reactome("/GeneCards/C2orf49/", seen))

    res <- reactome_pathways(typed)

    expect_true(res$ok)
    expect_length(seen$urls, 2)
    expect_match(seen$urls[1], paste0("/GeneCards/", typed, "/"), fixed = TRUE)
    expect_match(seen$urls[2], "/GeneCards/C2orf49/", fixed = TRUE)
  }
})

test_that("an orf symbol on a lettered chromosome keeps the letter in upper case", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome("/GeneCards/CXorf38/", seen))

  res <- reactome_pathways("cxorf38")

  expect_true(res$ok)
  expect_match(seen$urls[2], "/GeneCards/CXorf38/", fixed = TRUE)
})

test_that("the approved form of an orf symbol keeps a trailing letter in upper case", {
  # CXorf49B and C2orf27A are approved symbols. The second route asked is the
  # approved form, and all upper case is never asked for an orf symbol.
  second <- function(id) reactome_routes(id)[[2]]

  expect_identical(second("CXORF49B"), c("GeneCards", "CXorf49B"))
  expect_identical(second("c2orf27a"), c("GeneCards", "C2orf27A"))
  expect_identical(second("C2ORF49"), c("GeneCards", "C2orf49"))
  expect_length(reactome_routes("CXORF49B"), 2)
  expect_length(reactome_routes("c2orf27a"), 2)
  # A symbol already in its approved form has no second route.
  expect_length(reactome_routes("CXorf49B"), 1)
})

test_that("an orf symbol written as HGNC writes it costs one request on a miss", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome(character(), seen))

  res <- reactome_pathways("C9orf72")

  expect_identical(res$status, "no_data")
  expect_length(seen$urls, 1)
})

test_that("an answer from the UniProt mapping says it can come from an older name", {
  # B3GNT1 fits the accession pattern and is an older name of two genes. The
  # UniProt mapping matches gene names too, and it returns both genes' pathways.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome("/UniProt/B3GNT1/", seen))

  res <- reactome_pathways("B3GNT1")

  expect_true(res$ok)
  expect_length(seen$urls, 2)
  expect_match(seen$urls[1], "/GeneCards/B3GNT1/", fixed = TRUE)
  expect_match(res$detail, "UniProt mapping", fixed = TRUE)
  expect_match(res$detail, "older gene names", fixed = TRUE)
})

test_that("a UniProt accession is asked from the UniProt mapping", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome("/UniProt/P21359/", seen))

  res <- reactome_pathways("P21359")

  expect_true(res$ok)
  expect_match(seen$urls[length(seen$urls)], "data/mapping/UniProt/P21359/")
  # The same detail is on a real accession, and it reads true for it.
  expect_match(res$detail, "matches a UniProt accession", fixed = TRUE)
})

test_that("an isoform accession is asked as its entry accession", {
  # Reactome maps P04637 and answers 404 for P04637-2.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome("/UniProt/P04637/", seen))

  res <- reactome_pathways("p04637-2")

  expect_true(res$ok)
})

test_that("a symbol shaped like an accession is asked as a symbol first", {
  # P2RY12 fits the UniProt accession pattern and is a gene symbol.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome("/GeneCards/P2RY12/", seen))

  res <- reactome_pathways("P2RY12")

  expect_true(res$ok)
  expect_length(seen$urls, 1)
})

test_that("an Ensembl gene id is asked from the ENSEMBL mapping, unversioned", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    mock_reactome("data/mapping/ENSEMBL/ENSG00000196712/pathways", seen)
  )

  res <- reactome_pathways("ENSG00000196712.20")

  expect_true(res$ok)
  expect_length(seen$urls, 1)
})

test_that("an Entrez id is asked from the NCBI Gene mapping", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    mock_reactome("data/mapping/NCBI%20Gene/4763/pathways", seen)
  )

  res <- reactome_pathways("4763")

  expect_true(res$ok)
  expect_length(seen$urls, 1)
})

test_that("a 404 is the source having nothing, not the call failing", {
  # Reactome answers 404 for a gene with no pathways and for a name it does
  # not know.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 404L)
  })

  res <- reactome_pathways("NF1")

  expect_identical(res$status, "no_data")
  expect_identical(res$http, 404L)
  expect_match(res$detail, "no pathways for NF1")
})

test_that("a failed request is returned and no other mapping is tried", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    httr2::response(status_code = 500L)
  })

  res <- reactome_pathways("p21359", max_tries = 1)

  expect_identical(res$status, "error")
  expect_identical(res$http, 500L)
  expect_identical(calls, 1L)
})

test_that("no usable symbol never reaches the network", {
  reset_transport()
  expect_identical(reactome_pathways("")$status, "no_data")
  expect_identical(reactome_pathways(NULL)$status, "no_data")
})

# --- Each row's link points at its own pathway -------------------------------

test_that("source_url names the pathway on its own row", {
  # tibble() sees an earlier column, not the local variable of the same name,
  # so pathway_id[keep] inside it would subset the kept ids a second time.
  # After a record with no stable id, the links would be shifted or NA.
  body <- list(
    list(stId = "R-HSA-1", displayName = "a"),
    list(stId = "", displayName = "no id"),
    list(stId = "R-HSA-2", displayName = "b"),
    list(displayName = "no id either"),
    list(stId = "R-HSA-3", displayName = "c")
  )
  out <- reactome_parse_pathways(body)

  expect_identical(out$pathway_id, c("R-HSA-1", "R-HSA-2", "R-HSA-3"))
  expect_identical(basename(out$source_url), out$pathway_id)
})
