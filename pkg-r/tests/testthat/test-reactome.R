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
#
# data/query/uniprot:<id>/identifier answers the accession as plain text for a
# UniProt entry Reactome holds, here the ones in `accessions`, and 404 for
# anything else.
mock_reactome <- function(known, seen, accessions = character()) {
  function(req) {
    seen$urls <- c(seen$urls, req$url)
    if (grepl("data/query/uniprot:", req$url, fixed = TRUE)) {
      asked <- sub(".*uniprot:([^/]+)/identifier.*", "\\1", req$url)
      if (!asked %in% accessions) {
        return(httr2::response(status_code = 404L))
      }
      return(httr2::response(
        status_code = 200L,
        headers = list(`content-type` = "text/plain"),
        body = charToRaw(asked)
      ))
    }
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

# --- An input with the shape of a UniProt accession ---------------------------
# Some approved symbols have that shape, P2RY12 for example, and so do some
# older gene names, such as B3GNT1. data/query/uniprot:<id>/identifier answers
# 200 for an entry Reactome holds and 404 for a name, so it is asked first.

test_that("a UniProt accession is checked, then read from the UniProt mapping", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    mock_reactome("/UniProt/P21359/", seen, accessions = "P21359")
  )

  res <- reactome_pathways("P21359")

  expect_true(res$ok)
  expect_null(res$detail)
  expect_length(seen$urls, 2)
  expect_match(
    seen$urls[1],
    "data/query/uniprot:P21359/identifier",
    fixed = TRUE
  )
  expect_match(
    seen$urls[2],
    "data/mapping/UniProt/P21359/pathways",
    fixed = TRUE
  )
  expect_match(seen$urls[2], "species=9606", fixed = TRUE)
})

test_that("the recorded answers of the accession check are read as yes and no", {
  known <- read_fixture_text("reactome_query_p21359.txt")
  unknown <- read_fixture_text("reactome_query_b3gnt1.json")
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("uniprot:P21359/", req$url, fixed = TRUE)) {
      return(httr2::response(
        status_code = 200L,
        headers = list(`content-type` = "text/plain"),
        body = charToRaw(known)
      ))
    }
    mock_json(unknown, status = 404L)
  })

  expect_true(reactome_holds_accession("P21359")$held)
  expect_false(reactome_holds_accession("B3GNT1")$held)
})

test_that("an isoform accession is asked as its entry accession", {
  # Reactome holds P04637 and answers 404 for P04637-2.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    mock_reactome("/UniProt/P04637/", seen, accessions = "P04637")
  )

  res <- reactome_pathways("p04637-2")

  expect_true(res$ok)
  expect_length(seen$urls, 2)
  expect_match(seen$urls[1], "uniprot:P04637/identifier", fixed = TRUE)
  expect_match(seen$urls[2], "/UniProt/P04637/", fixed = TRUE)
})

test_that("an accession Reactome holds with no pathways is no_data in two requests", {
  # Q96LT7 is the C9orf72 protein. Reactome holds the entry and no pathway.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    mock_reactome(character(), seen, accessions = "Q96LT7")
  )

  res <- reactome_pathways("Q96LT7")

  expect_identical(res$status, "no_data")
  expect_identical(res$http, 404L)
  expect_length(seen$urls, 2)
  expect_false(any(grepl("GeneCards", seen$urls, fixed = TRUE)))
})

test_that("a symbol shaped like an accession is asked as a symbol", {
  # P2RY12 fits the UniProt accession pattern and is a gene symbol. Reactome
  # holds no UniProt entry of that name.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome("/GeneCards/P2RY12/", seen))

  res <- reactome_pathways("P2RY12")

  expect_true(res$ok)
  expect_null(res$detail)
  expect_length(seen$urls, 2)
  expect_match(seen$urls[1], "uniprot:P2RY12/identifier", fixed = TRUE)
  expect_match(seen$urls[2], "/GeneCards/P2RY12/", fixed = TRUE)
})

test_that("an older gene name shaped like an accession is no_data", {
  # B3GNT1 is an older name of B3GNT2 and of B4GAT1. The UniProt mapping
  # matches older names and would answer with the pathways of both genes, so
  # it is not asked for a name.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome("/UniProt/B3GNT1/", seen))

  res <- reactome_pathways("B3GNT1")

  expect_identical(res$status, "no_data")
  expect_length(seen$urls, 2)
  expect_match(seen$urls[2], "/GeneCards/B3GNT1/", fixed = TRUE)
  expect_false(any(grepl("mapping/UniProt", seen$urls, fixed = TRUE)))
})

test_that("a failed accession check ends the call", {
  # A guess between accession and symbol could return another gene's pathways.
  # Only the check fails here. Every mapping route would answer with pathways.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("data/query/uniprot:", req$url, fixed = TRUE)) {
      return(httr2::response(status_code = 500L))
    }
    mock_json('[{"stId":"R-HSA-1","displayName":"x"}]')
  })

  res <- reactome_pathways("P21359", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$http, 500L)
  expect_identical(res$source, "Reactome")
  expect_length(urls, 1)
  expect_match(urls, "data/query/uniprot:P21359/identifier", fixed = TRUE)
})

# A mocked Reactome whose accession check answers 200 with `body`, and whose
# mapping routes all answer with a pathway. `seen` collects the urls.
mock_reactome_check <- function(body, seen) {
  function(req) {
    seen$urls <- c(seen$urls, req$url)
    if (grepl("data/query/uniprot:", req$url, fixed = TRUE)) {
      return(httr2::response(
        status_code = 200L,
        headers = list(`content-type` = "text/plain"),
        body = charToRaw(body)
      ))
    }
    mock_json('[{"stId":"R-HSA-1","displayName":"x"}]')
  }
}

test_that("the identifier of another entry, or an empty body, means not held", {
  # The input is then asked as a symbol.
  for (body in c("Q9H244", "")) {
    reset_transport()
    seen <- new.env()
    httr2::local_mocked_responses(mock_reactome_check(body, seen))

    res <- reactome_pathways("P2RY12")

    expect_true(res$ok)
    expect_length(seen$urls, 2)
    expect_match(seen$urls[2], "data/mapping/GeneCards/P2RY12/", fixed = TRUE)
    expect_false(any(grepl("mapping/UniProt", seen$urls, fixed = TRUE)))
  }
})

test_that("the accession in the check's answer is read in any case and wrapping", {
  # Blanks, a byte-order mark, another case and one pair of double quotes
  # around the accession all still name the entry that was asked for.
  bodies <- c(
    " P21359\n",
    "p21359",
    "\"P21359\"",
    "\ufeffP21359",
    "\ufeff \"p21359\"\r\n"
  )
  for (body in bodies) {
    reset_transport()
    seen <- new.env()
    httr2::local_mocked_responses(mock_reactome_check(body, seen))

    res <- reactome_pathways("P21359")

    expect_true(res$ok)
    expect_length(seen$urls, 2)
    expect_match(seen$urls[2], "data/mapping/UniProt/P21359/", fixed = TRUE)
  }
})

test_that("a check answer that is not an identifier is an error", {
  # A page of HTML or a JSON body does not say whether Reactome holds the
  # entry. Reading it as "not held" would turn every accession into no_data.
  bodies <- c(
    "<!doctype html><html><body>Reactome</body></html>",
    "{\"identifier\":\"P21359\"}",
    "[\"P21359\"]",
    "P21359 TP53",
    "\"\"P21359\"\""
  )
  for (body in bodies) {
    reset_transport()
    seen <- new.env()
    httr2::local_mocked_responses(mock_reactome_check(body, seen))

    res <- reactome_pathways("P21359")

    expect_false(res$ok)
    expect_identical(res$status, "error")
    expect_identical(res$source, "Reactome")
    expect_identical(res$http, 200L)
    expect_match(res$detail, "P21359", fixed = TRUE)
    expect_match(res$detail, "could not be read", fixed = TRUE)
    # The answer is unknown, so no mapping route is asked.
    expect_length(seen$urls, 1)
  }
})

test_that("a plain symbol is not checked as an accession", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_reactome(character(), seen))

  reactome_pathways("TP53")
  reactome_pathways("HLA-A")

  expect_length(seen$urls, 2)
  expect_false(any(grepl("data/query", seen$urls, fixed = TRUE)))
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

  res <- reactome_pathways("nf1", max_tries = 1)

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
