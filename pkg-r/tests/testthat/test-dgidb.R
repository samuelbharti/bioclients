# --- The recorded fixtures --------------------------------------------------

test_that("the recorded DGIdb fixture parses to the interaction count", {
  body <- read_fixture("dgidb_nf1.json")
  out <- dgidb_parse_genes(body, "NF1")

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 1L)
  expect_identical(out$symbol, "NF1")
  expect_identical(out$concept_id, "hgnc:7765")
  expect_identical(out$interaction_count, 2L)
  expect_identical(out$source_url, "https://dgidb.org/genes/hgnc:7765")
})

# --- A real zero is not a miss -----------------------------------------------
# Collapsing the two would report an unknown gene as known-not-druggable, a much
# stronger claim than the data supports.

test_that("a gene DGIdb knows with no interactions is a real zero", {
  body <- read_fixture("dgidb_zero.json")
  out <- dgidb_parse_genes(body, "XYZ")

  expect_identical(out$interaction_count, 0L)
  expect_false(is.na(out$interaction_count))
  expect_identical(out$concept_id, "hgnc:1")
})

test_that("a gene DGIdb has never heard of is NA, not zero", {
  body <- read_fixture("dgidb_empty.json")
  out <- dgidb_parse_genes(body, "NOSUCHGENE")

  expect_true(is.na(out$interaction_count))
  expect_true(is.na(out$concept_id))
  expect_true(is.na(out$source_url))
})

test_that("the two cases are distinguishable in one batch", {
  body <- read_fixture("dgidb_zero.json")
  out <- dgidb_parse_genes(body, c("XYZ", "NOSUCHGENE"))

  expect_identical(nrow(out), 2L)
  expect_identical(out$interaction_count[1], 0L)
  expect_true(is.na(out$interaction_count[2]))
})

# --- Order and alignment -----------------------------------------------------

test_that("rows come back in input order regardless of response order", {
  # DGIdb returns nodes in its own order, so a caller zipping by position needs
  # this. Matching is by name, not by index.
  body <- list(
    data = list(
      genes = list(
        nodes = list(
          list(
            name = "BRAF",
            conceptId = "hgnc:1097",
            interactions = list(list())
          ),
          list(name = "NF1", conceptId = "hgnc:7765", interactions = list())
        )
      )
    )
  )
  out <- dgidb_parse_genes(body, c("NF1", "BRAF"))

  expect_identical(out$symbol, c("NF1", "BRAF"))
  expect_identical(out$interaction_count, c(0L, 1L))
})

test_that("symbols are matched case-insensitively", {
  body <- read_fixture("dgidb_nf1.json")
  expect_identical(dgidb_parse_genes(body, "nf1")$interaction_count, 2L)
})

# --- The client half ---------------------------------------------------------

test_that("dgidb_genes sends the whole list in one request", {
  # The query takes a list, so N genes DGIdb finds cost one request, not N.
  reset_transport()
  calls <- 0L
  sent <- NULL
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    sent <<- req$body$data$variables$names
    mock_json(
      '{"data":{"genes":{"nodes":[
        {"name":"NF1","conceptId":"hgnc:7765","interactions":[]},
        {"name":"BRAF","conceptId":"hgnc:1097","interactions":[]},
        {"name":"EGFR","conceptId":"hgnc:3236","interactions":[]}
      ]}}}'
    )
  })

  dgidb_genes(c("NF1", "BRAF", "EGFR"))

  expect_identical(calls, 1L)
  expect_length(sent, 3)
})

# --- Gene names with a lower-case letter -------------------------------------

# A mock DGIdb. The `names` list answers with `listed`, the single-name query
# with the stored reply for C9ORF72, MCR and TP5, and the concept-id query
# with the stored reply for the two genes found. `seen` records each query.
dgidb_case_mock <- function(seen, listed = "dgidb_empty.json", by_name = NULL) {
  text <- function(name) {
    paste(
      readLines(testthat::test_path("fixtures", name), warn = FALSE),
      collapse = ""
    )
  }
  function(req) {
    query <- req$body$data$query
    kind <- if (grepl("genes(names:", query, fixed = TRUE)) {
      "names"
    } else if (grepl("genes(conceptIds:", query, fixed = TRUE)) {
      "ids"
    } else {
      "name"
    }
    seen$kinds <- c(seen$kinds, kind)
    seen$variables[[kind]] <- req$body$data$variables
    if (kind == "name" && !is.null(by_name)) {
      return(by_name)
    }
    mock_json(text(switch(
      kind,
      names = listed,
      name = "dgidb_by_name.json",
      ids = "dgidb_by_id.json"
    )))
  }
}

test_that("a gene name with a lower-case letter is found", {
  # DGIdb stores C9orf72 with lower-case letters, and its `names` list finds
  # it in neither case. The single `name` argument does.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(dgidb_case_mock(seen))

  res <- dgidb_genes(c("C9orf72", "MCR", "TP5"))
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_identical(seen$kinds, c("names", "name", "ids"))
  expect_identical(out$symbol, c("C9ORF72", "MCR", "TP5"))
  expect_identical(out$concept_id[1], "hgnc:28337")
  expect_identical(out$interaction_count[1], 1L)
  expect_identical(out$source_url[1], "https://dgidb.org/genes/hgnc:28337")
})

test_that("the single name matches a prefix and only the equal name is kept", {
  # `name: "MCR"` returns mCR and MCRS1, and `name: "TP5"` returns eight
  # genes, none of them named TP5.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(dgidb_case_mock(seen))

  out <- biohttp::body_or_null(dgidb_genes(c("C9orf72", "MCR", "TP5")))

  expect_identical(out$concept_id[2], "ncbigene:359995")
  expect_true(is.na(out$concept_id[3]))
  expect_true(is.na(out$interaction_count[3]))
  expect_identical(
    unlist(seen$variables$ids$ids),
    c("hgnc:28337", "ncbigene:359995")
  )
})

test_that("only the symbols the list missed are looked up by name", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(dgidb_case_mock(seen, "dgidb_nf1.json"))

  out <- biohttp::body_or_null(dgidb_genes(c("NF1", "C9orf72")))

  expect_identical(unlist(seen$variables$name, use.names = FALSE), "C9ORF72")
  expect_identical(out$symbol, c("NF1", "C9ORF72"))
  expect_identical(out$interaction_count, c(2L, 1L))
})

test_that("a gene DGIdb does not have stays NA after the lookup by name", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(dgidb_case_mock(
    seen,
    by_name = mock_json('{"data":{"g1":{"nodes":[]}}}')
  ))

  res <- dgidb_gene("NOSUCHGENE")

  expect_true(res$ok)
  expect_identical(seen$kinds, c("names", "name"))
  expect_true(is.na(biohttp::body_or_null(res)$interaction_count))
})

test_that("the lookup by name goes out 500 symbols to a request", {
  # One request with thousands of aliased fields takes DGIdb long enough to
  # reach the timeout.
  reset_transport()
  sizes <- integer()
  httr2::local_mocked_responses(function(req) {
    query <- req$body$data$query
    if (grepl("genes(names:", query, fixed = TRUE)) {
      return(mock_json('{"data":{"genes":{"nodes":[]}}}'))
    }
    sizes <<- c(sizes, length(req$body$data$variables))
    mock_json('{"data":{}}')
  })
  symbols <- paste0("NOSUCHGENE", seq_len(1201))

  res <- dgidb_genes(symbols)
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_identical(sizes, c(500L, 500L, 201L))
  expect_identical(nrow(out), 1201L)
  expect_true(all(is.na(out$interaction_count)))
})

test_that("genes found in different chunks are read in one request", {
  reset_transport()
  kinds <- character()
  asked <- NULL
  httr2::local_mocked_responses(function(req) {
    query <- req$body$data$query
    variables <- req$body$data$variables
    if (grepl("genes(names:", query, fixed = TRUE)) {
      kinds <<- c(kinds, "names")
      return(mock_json('{"data":{"genes":{"nodes":[]}}}'))
    }
    if (grepl("genes(conceptIds:", query, fixed = TRUE)) {
      kinds <<- c(kinds, "ids")
      asked <<- unlist(variables$ids)
      return(mock_json(
        '{"data":{"genes":{"nodes":[
          {"name":"Aa1","conceptId":"x:1","interactions":[{}]},
          {"name":"Bb2","conceptId":"x:2","interactions":[]}
        ]}}}'
      ))
    }
    kinds <<- c(kinds, "name")
    # The first chunk holds AA1 as its first symbol and the second chunk
    # holds BB2 as its first symbol.
    hit <- if (identical(variables$g1, "AA1")) {
      '{"name":"Aa1","conceptId":"x:1"}'
    } else {
      '{"name":"Bb2","conceptId":"x:2"}'
    }
    mock_json(sprintf('{"data":{"g1":{"nodes":[%s]}}}', hit))
  })
  symbols <- c("AA1", paste0("NOSUCHGENE", seq_len(499)), "BB2")

  out <- biohttp::body_or_null(dgidb_genes(symbols))

  expect_identical(kinds, c("names", "name", "name", "ids"))
  expect_identical(asked, c("x:1", "x:2"))
  expect_identical(out$interaction_count[c(1, 501)], c(1L, 0L))
  expect_true(all(is.na(out$interaction_count[2:500])))
})

test_that("a failed lookup by name fails the call", {
  # A row of NA would say DGIdb does not have the gene, and that is not known.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(dgidb_case_mock(
    seen,
    by_name = mock_json("{}", status = 500L)
  ))

  res <- dgidb_genes(c("C9orf72", "NF1"), max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$http, 500L)
  expect_null(biohttp::body_or_null(res))
})

test_that("dgidb_gene returns an ok envelope carrying the table", {
  reset_transport()
  fixture <- paste(
    readLines(testthat::test_path("fixtures", "dgidb_nf1.json"), warn = FALSE),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- dgidb_gene("NF1")

  expect_true(res$ok)
  expect_identical(res$source, "DGIdb")
  expect_identical(biohttp::body_or_null(res)$interaction_count, 2L)
})

test_that("a blank symbol is no_data and never reaches the network", {
  reset_transport()
  expect_identical(dgidb_gene("")$status, "no_data")
})
