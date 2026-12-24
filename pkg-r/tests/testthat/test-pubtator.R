# --- The recorded fixtures --------------------------------------------------

test_that("the recorded PubTator fixture parses as expected", {
  body <- read_fixture("pubtator_search_tp53.json")
  out <- pubtator_parse_results(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$pmid[1], "36197410")
  expect_identical(out$title[1], "TP53 or Not TP53: That Is the Question.")
  expect_identical(out$journal[1], "Clin Cancer Res")
})

test_that("authors is a list column", {
  # An article has any number, and flattening them to one string would make
  # them unusable without re-splitting.
  body <- read_fixture("pubtator_search_tp53.json")
  out <- pubtator_parse_results(body)

  expect_type(out$authors, "list")
  expect_true(length(out$authors[[1]]) > 1)
})

test_that("the count comes off the recorded fixture", {
  body <- read_fixture("pubtator_search_tp53.json")
  expect_false(is.na(pubtator_parse_count(body)))
})

# --- A count of zero is an answer --------------------------------------------

test_that("the zero fixture is a real count with no results", {
  body <- read_fixture("pubtator_search_zero.json")

  expect_identical(pubtator_parse_count(body), 0L)
  expect_null(pubtator_parse_results(body))
})

test_that("a count of zero comes back ok, not no_data", {
  # PubTator has searched the whole corpus either way, so 0 is a measurement.
  # Contrast impc.R, where 0 is refused because "no phenotype found" cannot be
  # told from "never phenotyped".
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"results":[],"count":0}')
  })

  # 999999999 is no gene's id. The live answer to @GENE_999999999 is a count
  # of 0.
  res <- pubtator_gene_literature(entrez = 999999999)

  expect_true(res$ok)
  expect_identical(res$data$count, 0L)
  expect_null(res$data$results)
})

test_that("an absent count is no_data, unlike a zero one", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json('{"results":[]}'))

  expect_identical(pubtator_gene_literature("TP53", 7157)$status, "no_data")
})

# --- The entity token --------------------------------------------------------

test_that("the Entrez id is preferred over the symbol", {
  # @GENE_7157 names TP53 by its Entrez id. @GENE_TP53 relies on PubTator resolving the
  # symbol, which can go wrong for an alias.
  expect_identical(pubtator_entity("TP53", 7157), "@GENE_7157")
  expect_identical(pubtator_entity("TP53", "7157"), "@GENE_7157")
})

test_that("the symbol is the fallback when there is no Entrez id", {
  expect_identical(pubtator_entity("TP53"), "@GENE_TP53")
  expect_identical(pubtator_entity("tp53"), "@GENE_TP53")
  expect_identical(pubtator_entity("TP53", NULL), "@GENE_TP53")
})

test_that("a non-numeric entrez falls back instead of being sent", {
  expect_identical(pubtator_entity("TP53", "not-an-id"), "@GENE_TP53")
})

test_that("a numeric Entrez id is written in full, not in scientific form", {
  # as.character(100000) is "1e+05", which is no id.
  expect_identical(pubtator_entity("TP53", 100000), "@GENE_100000")
  expect_identical(pubtator_entity("TP53", 1e5 + 1), "@GENE_100001")
  expect_identical(pubtator_entity(NULL, 100000000), "@GENE_100000000")
  expect_identical(pubtator_entity(NULL, 4512L), "@GENE_4512")
})

test_that("a numeric entrez that is no id falls back to the symbol", {
  # A table can use 0 or -1 for "no id". The same values as text fall back
  # too.
  for (no_id in list(0, -1, -7157, 7157.5, Inf, NaN, NA_real_, NA_integer_)) {
    expect_identical(pubtator_entity("TP53", no_id), "@GENE_TP53")
    expect_null(pubtator_entity(NULL, no_id))
  }
  expect_identical(pubtator_entity("TP53", "0"), "@GENE_TP53")
  expect_identical(pubtator_entity("TP53", "-1"), "@GENE_TP53")
  expect_identical(pubtator_entity("TP53", "7157.5"), "@GENE_TP53")
})

test_that("a call with an entrez that is no id looks the symbol up", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("entity/autocomplete/", req$url, fixed = TRUE)) {
      return(mock_json(read_fixture_text("pubtator_autocomplete_hla_b.json")))
    }
    mock_json('{"results":[],"count":12}')
  })

  res <- pubtator_gene_literature("HLA-B", -1)

  expect_true(res$ok)
  expect_identical(res$data$entity, "@GENE_HLA_B")
  expect_length(urls, 2L)
  expect_identical(pubtator_gene_literature(NULL, 0)$status, "no_data")
  expect_length(urls, 2L)
})

test_that("neither argument usable is NULL", {
  expect_null(pubtator_entity())
  expect_null(pubtator_entity(""))
  expect_null(pubtator_entity(NULL, NULL))
})

# --- A symbol is looked up before it is searched -----------------------------

# A mock PubTator3. The entity lookup answers with `lookup` and the search
# with `search`. seen$urls lists the requests in order.
pubtator_mock <- function(
  seen,
  lookup = "[]",
  search = '{"results":[],"count":12}',
  lookup_status = 200L
) {
  function(req) {
    seen$urls <- c(seen$urls, req$url)
    if (grepl("entity/autocomplete/", req$url, fixed = TRUE)) {
      return(mock_json(lookup, status = lookup_status))
    }
    mock_json(search)
  }
}

# The stored lookup answers are the live ones of 2026-12-23, for query=HLA-B,
# SET and MLL with concept=gene and limit=100. The SET answer is cut to its
# first 10 genes and the MLL answer to its first 3.
pubtator_lookup_fixture <- function(name) {
  read_fixture_text(paste0("pubtator_autocomplete_", name, ".json"))
}

test_that("a symbol with a hyphen is searched under the id PubTator lists for it", {
  # PubTator writes HLA-B as @GENE_HLA_B. @GENE_HLA-B counts 0.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    pubtator_mock(seen, lookup = pubtator_lookup_fixture("hla_b"))
  )

  res <- pubtator_gene_literature("HLA-B")

  expect_true(res$ok)
  expect_identical(res$data$entity, "@GENE_HLA_B")
  expect_identical(res$data$count, 12L)
  expect_length(seen$urls, 2L)
  expect_match(seen$urls[1], "entity/autocomplete/", fixed = TRUE)
  expect_match(seen$urls[1], "query=HLA-B", fixed = TRUE)
  expect_match(seen$urls[1], "concept=gene", fixed = TRUE)
  expect_match(seen$urls[2], "text=%40GENE_HLA_B", fixed = TRUE)
  expect_match(res$data$source_url, "query=%40GENE_HLA_B", fixed = TRUE)
})

test_that("the gene whose name equals the symbol is used, not the first one listed", {
  # The lookup for SET lists SETD2 first and SET ninth.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    pubtator_mock(seen, lookup = pubtator_lookup_fixture("set"))
  )

  expect_identical(pubtator_gene_literature("set")$data$entity, "@GENE_SET")
  expect_match(seen$urls[2], "text=%40GENE_SET&|text=%40GENE_SET$")
})

test_that("a symbol PubTator lists no gene for is no_data, not a count of 0", {
  # The live lookup for MT-CO1 is an empty array: PubTator names that gene
  # COX1, and its id is @GENE_COX1.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(pubtator_mock(seen, lookup = "[]"))

  res <- pubtator_gene_literature("MT-CO1")

  expect_identical(res$status, "no_data")
  expect_null(res$data)
  expect_match(res$detail, "no gene named MT-CO1", fixed = TRUE)
  expect_match(res$detail, "Entrez id", fixed = TRUE)
  # The search is never sent.
  expect_length(seen$urls, 1L)
})

test_that("a symbol that is only a synonym of another gene is no_data", {
  # MLL is a synonym of KMT2A. No gene is named MLL.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    pubtator_mock(seen, lookup = pubtator_lookup_fixture("mll"))
  )

  res <- pubtator_gene_literature("MLL")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "no gene named MLL", fixed = TRUE)
  expect_length(seen$urls, 1L)
})

# A lookup answer of 100 genes, the most the route sends, none of them named
# for the symbol. The live lookup for T is such a list.
pubtator_full_lookup <- function() {
  jsonlite::toJSON(
    lapply(seq_len(100), function(i) {
      list(
        `_id` = sprintf("@GENE_TX%d", i),
        biotype = "gene",
        name = sprintf("TX%d", i)
      )
    }),
    auto_unbox = TRUE
  )
}

test_that("a full lookup list without the name falls back to the symbol's own token", {
  # The gene may be past the end of the list, so the symbol is searched
  # under the token built from its name.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    pubtator_mock(seen, lookup = pubtator_full_lookup())
  )

  res <- pubtator_gene_literature("T")

  expect_true(res$ok)
  expect_identical(res$data$entity, "@GENE_T")
  expect_match(seen$urls[2], "text=%40GENE_T$|text=%40GENE_T&")
})

test_that("a count of 0 after a full lookup list is no_data", {
  # Neither the lookup nor the search shows that PubTator has the gene.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    pubtator_mock(
      seen,
      lookup = pubtator_full_lookup(),
      search = '{"results":[],"count":0}'
    )
  )

  res <- pubtator_gene_literature("T")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "no gene named T", fixed = TRUE)
})

test_that("an Entrez id is searched with no lookup", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(pubtator_mock(seen))

  res <- pubtator_gene_literature("HLA-B", 3106)

  expect_identical(res$data$entity, "@GENE_3106")
  expect_length(seen$urls, 1L)
  expect_match(seen$urls[1], "search/", fixed = TRUE)
})

test_that("a failed lookup is a failure, not a gene with no articles", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    pubtator_mock(seen, lookup = '{"detail":"down"}', lookup_status = 503L)
  )
  down <- pubtator_gene_literature("HLA-B", max_tries = 1)
  expect_false(down$ok)
  expect_identical(down$http, 503L)

  # biohttp calls a 404 no_data. The lookup answers 200 for a symbol it does
  # not know, so a 404 means the route is gone.
  reset_transport()
  httr2::local_mocked_responses(
    pubtator_mock(seen, lookup = "{}", lookup_status = 404L)
  )
  gone <- pubtator_gene_literature("HLA-B", max_tries = 1)
  expect_identical(gone$status, "error")
  expect_identical(gone$http, 404L)
})

test_that("a lookup answer that is not a list of entities is an error", {
  # The route answers a limit over 100 with an array holding one message.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    pubtator_mock(
      seen,
      lookup = '["You can not retrieve more than 100 variants."]'
    )
  )

  res <- pubtator_gene_literature("HLA-B")

  expect_identical(res$status, "error")
  expect_match(res$detail, "100 variants", fixed = TRUE)
  expect_length(seen$urls, 1L)
})

# --- The client half ---------------------------------------------------------

test_that("the entity token is what gets searched", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"results":[],"count":0}')
  })

  pubtator_gene_literature("TP53", 7157)

  expect_match(url, "search/", fixed = TRUE)
  expect_match(url, "text=%40GENE_7157")
})

test_that("the reported entity matches what was queried", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"results":[],"count":12}')
  })

  out <- biohttp::body_or_null(pubtator_gene_literature("TP53", 7157))

  expect_identical(out$entity, "@GENE_7157")
  expect_identical(out$count, 12L)
})

test_that("no usable gene never reaches the network", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(pubtator_mock(seen))

  expect_identical(pubtator_gene_literature("")$status, "no_data")
  expect_identical(pubtator_gene_literature(NULL, NULL)$status, "no_data")
  expect_null(seen$urls)
})

# --- The year ----------------------------------------------------------------

test_that("year is the four-digit year, not the full date", {
  # PubTator3 sends `date` as an ISO time, "2022-12-15T00:00:00Z" in the
  # fixture.
  body <- read_fixture("pubtator_search_tp53.json")
  out <- pubtator_parse_results(body)

  expect_identical(body$results[[1]]$date, "2022-12-15T00:00:00Z")
  expect_identical(out$year[1], "2022")
  expect_true(all(is.na(out$year) | grepl("^[0-9]{4}$", out$year)))
})

test_that("a date with no year in front is NA", {
  body <- list(
    results = list(
      list(pmid = 1, date = "unknown"),
      list(pmid = 2)
    )
  )
  expect_identical(pubtator_parse_results(body)$year, c(NA_character_, NA))
})
