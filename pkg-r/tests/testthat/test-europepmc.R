# --- The recorded fixtures --------------------------------------------------

test_that("the recorded NF1 search fixture parses as expected", {
  body <- read_fixture("europepmc_nf1.json")
  out <- europepmc_parse_results(body)

  expect_s3_class(out, "tbl_df")
  expect_true(nrow(out) > 0)
  expect_false(is.na(out$title[1]))
  expect_identical(europepmc_parse_count(body), 2530L)
})

test_that("the recorded BRAF V600E search fixture parses as expected", {
  body <- read_fixture("europepmc_braf_v600e.json")
  out <- europepmc_parse_results(body)

  expect_s3_class(out, "tbl_df")
  expect_true(nrow(out) > 0)
})

test_that("the citation fields are present", {
  body <- read_fixture("europepmc_braf_v600e.json")
  out <- europepmc_parse_results(body)

  expect_true(all(
    c(
      "title",
      "authors",
      "year",
      "journal",
      "pmid",
      "doi",
      "cited_by",
      "source",
      "source_id",
      "source_url"
    ) %in%
      names(out)
  ))
  expect_type(out$cited_by, "double")
})

# --- Titles ------------------------------------------------------------------

test_that("a title has its HTML entities unescaped and its inline tags removed", {
  # europepmc_titles.json is the live answer of 2026-12-23 to "BRAF" AND
  # "V600E", sorted by P_PDATE_D desc, cut to three records. Europe PMC sends
  # the tags of a title escaped, as &lt;i&gt;BRAF&lt;/i&gt;.
  body <- read_fixture("europepmc_titles.json")
  raw <- vapply(body$resultList$result, function(rec) rec$title, character(1))
  out <- europepmc_parse_results(body)

  expect_match(raw[1], "&lt;i&gt;BRAF&lt;/i&gt;", fixed = TRUE)
  expect_match(
    out$title[1],
    "recombination repair in BRAF V600E\u2011mutated colorectal cancer cells.",
    fixed = TRUE
  )
  expect_match(
    out$title[2],
    "suppresses BRAFV600-mutant melanoma",
    fixed = TRUE
  )
  expect_identical(
    out$title[3],
    "AI-based prediction of actionable genomic alterations from H&E-stained slides."
  )
  expect_false(any(grepl("&lt;|&gt;|&amp;|<i>|<sup>", out$title)))
})

test_that("tags sent as they are come out of a title too", {
  # The title of preprint PPR1396031, as Europe PMC sent it.
  body <- list(
    resultList = list(
      result = list(
        list(
          id = "PPR1396031",
          source = "PPR",
          title = "the eIF4E-regulated translatome in BRAF  <sup>V600E</sup>  melanoma cells"
        )
      )
    )
  )
  expect_identical(
    europepmc_parse_results(body)$title,
    "the eIF4E-regulated translatome in BRAF  V600E  melanoma cells"
  )
})

test_that("a less-than sign in a title is text, not a tag", {
  title <- function(text) {
    europepmc_parse_results(list(
      resultList = list(
        result = list(list(id = "1", source = "MED", title = text))
      )
    ))$title
  }

  expect_identical(title("Outcome when p &lt; 0.05"), "Outcome when p < 0.05")
  expect_identical(
    title("Cells with a&lt;b and b&gt;c"),
    "Cells with a<b and b>c"
  )
  expect_identical(
    title("5&#39;-nucleotidase &amp;lt; 3"),
    "5'-nucleotidase &lt; 3"
  )
  expect_identical(
    title("TNF-&#x3b1; and IL-1&#946;"),
    "TNF-\u03b1 and IL-1\u03b2"
  )
  expect_identical(title("H<sub>2</sub>O<sup>+</sup>"), "H2O+")
  expect_true(is.na(title(NULL)))
})

test_that("a power of ten is written with a caret", {
  # Without the caret, 10<sup>7</sup> reads 107 and 10<sup>-6</sup> reads
  # 10-6. Europe PMC sends most tags escaped.
  expect_identical(
    europepmc_plain_title(c(
      "Microfiber knot resonator with 10<sup>7</sup> Q-factor record.",
      "Detection Sensitivity down to 4 \u00d7 10<sup>-6</sup>.",
      "Dose of 10&lt;sup&gt;7&lt;/sup&gt; cells",
      "IC50 below 10&lt;sup&gt;-6&lt;/sup&gt; M",
      "2 x 10<sup>+3</sup> and 5x10<SUP>\u22129</SUP>",
      "1.5&times;10&lt;sup&gt; 12 &lt;/sup&gt;",
      "10<sup>-10</sup> mbar and 10<sup>-6</sup> mbar"
    )),
    c(
      "Microfiber knot resonator with 10^7 Q-factor record.",
      "Detection Sensitivity down to 4 \u00d7 10^-6.",
      "Dose of 10^7 cells",
      "IC50 below 10^-6 M",
      "2 x 10^+3 and 5x10^\u22129",
      "1.5\u00d710^12",
      "10^-10 mbar and 10^-6 mbar"
    )
  )
})

test_that("a superscript number after any other digit loses its tag only", {
  # An isotope, a footnote mark, and a 10 that ends a longer number or
  # follows a letter are no powers of ten.
  expect_identical(
    europepmc_plain_title(c(
      "H2<sup>18</sup>O labelling",
      "A trial from 2020<sup>1</sup>",
      "110<sup>2</sup> and 2.10<sup>3</sup> and 2,10<sup>3</sup>",
      "PM10<sup>2</sup> and IL-10<sup>-/-</sup> mice",
      "10<sup>high</sup> and 10<sub>7</sub>"
    )),
    c(
      "H218O labelling",
      "A trial from 20201",
      "1102 and 2.103 and 2,103",
      "PM102 and IL-10-/- mice",
      "10high and 107"
    )
  )
})

test_that("any other superscript or subscript loses its tag only", {
  expect_identical(
    europepmc_plain_title(c(
      "Ca&lt;sup&gt;2+&lt;/sup&gt; signalling",
      "CD4&lt;sup&gt;+&lt;/sup&gt; and CD8&lt;sup&gt;-&lt;/sup&gt; T cells",
      "H&lt;sub&gt;2&lt;/sub&gt;O",
      "IC&lt;sub&gt;50&lt;/sub&gt; of 10&lt;sub&gt;2&lt;/sub&gt;",
      "<sup>13</sup>C in PD-1<sup>high</sup> cells",
      "area in m<sup>2</sup>"
    )),
    c(
      "Ca2+ signalling",
      "CD4+ and CD8- T cells",
      "H2O",
      "IC50 of 102",
      "13C in PD-1high cells",
      "area in m2"
    )
  )
})

test_that("common named entities become their characters", {
  expect_identical(
    europepmc_plain_title(c(
      "IL-1&beta; and TNF-&alpha;",
      "&Delta;F508 and &Omega;",
      "Crohn&rsquo;s &lsquo;x&rsquo; and &ldquo;y&rdquo;",
      "p&nbsp;&lt;&nbsp;0.05",
      "2010&ndash;2020 &mdash; a review&hellip;",
      "37&deg;C &plusmn; 2, 3&times;10 &micro;M",
      "final &sigmaf; and &sigma;"
    )),
    c(
      "IL-1\u03b2 and TNF-\u03b1",
      "\u0394F508 and \u03a9",
      "Crohn\u2019s \u2018x\u2019 and \u201cy\u201d",
      "p\u00a0<\u00a00.05",
      "2010\u20132020 \u2014 a review\u2026",
      "37\u00b0C \u00b1 2, 3\u00d710 \u00b5M",
      "final \u03c2 and \u03c3"
    )
  )
})

test_that("every Greek letter has its entity, in both cases", {
  small <- names(EUROPEPMC_GREEK)[EUROPEPMC_GREEK >= 0x3B1]
  capital <- names(EUROPEPMC_GREEK)[EUROPEPMC_GREEK < 0x3B1]

  expect_length(small, 25L)
  expect_length(capital, 24L)
  expect_setequal(tolower(capital), setdiff(small, "sigmaf"))
  expect_identical(
    europepmc_plain_title(paste0(
      "&",
      c("Alpha", "Omega", "alpha", "omega"),
      ";"
    )),
    c("\u0391", "\u03a9", "\u03b1", "\u03c9")
  )
})

test_that("an entity with an unknown name stays as text", {
  expect_identical(
    europepmc_plain_title(c(
      "AT&T; and R&D;",
      "&notanentity; &ALPHA; &#0; &#xD800; &#1114112;",
      "A &amp;amp; B and &amp;alpha;"
    )),
    c(
      "AT&T; and R&D;",
      "&notanentity; &ALPHA; &#0; &#xD800; &#1114112;",
      "A &amp; B and &alpha;"
    )
  )
})

# --- Grounding ---------------------------------------------------------------

test_that("a record with a PMID is grounded on it", {
  body <- list(
    resultList = list(
      result = list(
        list(id = "36197410", source = "MED", pmid = "36197410", title = "x")
      )
    )
  )
  out <- europepmc_parse_results(body)

  expect_identical(out$source_id, "PMID:36197410")
  expect_identical(out$source_url, "https://europepmc.org/article/MED/36197410")
})

test_that("a record with no PMID falls back to source and id", {
  # A preprint or a patent has no PMID and is still citable.
  body <- list(
    resultList = list(
      result = list(
        list(id = "PPR123456", source = "PPR", title = "a preprint")
      )
    )
  )
  expect_identical(europepmc_parse_results(body)$source_id, "PPR:PPR123456")
})

test_that("no results is NULL", {
  expect_null(europepmc_parse_results(list(resultList = list(result = list()))))
})

test_that("a named body with no result list is NULL, not a row for each field", {
  # The error body has two fields. Read as records, they would be two rows
  # of NA.
  body <- list(
    errCode = 404L,
    errMsg = "Invalid page size provided. Valid size is between 1 and 1000"
  )
  expect_null(europepmc_parse_results(body))
  expect_null(europepmc_parse_results(list(hitCount = 3L)))
  expect_null(europepmc_parse_results(list(result = list(list(id = "1")))))
})

test_that("a bare list of records is read as the records", {
  records <- read_fixture("europepmc_titles.json")$resultList$result
  out <- europepmc_parse_results(records)

  expect_null(names(records))
  expect_identical(nrow(out), 3L)
  expect_identical(
    out,
    europepmc_parse_results(list(resultList = list(result = records)))
  )
  expect_null(europepmc_parse_results(list()))
})

# --- The query builder -------------------------------------------------------

test_that("terms are quoted so a multi-word term is one phrase", {
  expect_identical(europepmc_query("BRAF"), "\"BRAF\"")
  expect_identical(
    europepmc_query("BRAF", "V600E"),
    "\"BRAF\" AND \"V600E\""
  )
})

test_that("a quote inside a term cannot close the phrase early", {
  # An unescaped quote would end the phrase and turn the rest into query syntax.
  expect_identical(europepmc_query("BRAF\" OR x:\""), "\"BRAF OR x:\"")
})

test_that("blank terms are dropped, not quoted empty", {
  expect_identical(europepmc_query("BRAF", NA, ""), "\"BRAF\"")
  expect_null(europepmc_query(""))
  expect_null(europepmc_query())
})

# --- A count of zero is an answer --------------------------------------------

test_that("the zero fixture is a real count, not a missing one", {
  body <- read_fixture("europepmc_zero.json")

  expect_identical(europepmc_parse_count(body), 0L)
  expect_false(is.na(europepmc_parse_count(body)))
})

test_that("a count of zero comes back ok, not no_data", {
  # A gene with no literature has to look different from an outage.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"hitCount":0,"resultList":{"result":[]}}')
  })

  res <- europepmc_count(europepmc_query("XYZ999"))

  expect_true(res$ok)
  expect_identical(res$status, "ok")
  expect_identical(res$data$count, 0L)
})

test_that("an absent hitCount is no_data, unlike a zero one", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json("{}"))

  expect_identical(europepmc_count("NF1")$status, "no_data")
})

test_that("an empty search is no_data, because there are no rows", {
  # Being asked how many and being asked for which are different questions.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"hitCount":0,"resultList":{"result":[]}}')
  })

  expect_identical(europepmc_search("XYZ999")$status, "no_data")
})

# --- The client half ---------------------------------------------------------

test_that("the count request asks for one idlist row, not a page of results", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"hitCount":7}')
  })

  europepmc_count("NF1")

  expect_match(url, "resultType=idlist", fixed = TRUE)
  expect_match(url, "pageSize=1", fixed = TRUE)
})

test_that("the search reports the total alongside the page", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(
      '{"hitCount":2530,"resultList":{"result":[{"id":"1","source":"MED"}]}}'
    )
  })

  out <- biohttp::body_or_null(europepmc_search("NF1"))

  expect_identical(out$count, 2530L)
  expect_identical(nrow(out$results), 1L)
  expect_identical(out$query, "NF1")
})

# --- The order ---------------------------------------------------------------

# A mock that keeps the query of each request.
europepmc_query_mock <- function(seen) {
  function(req) {
    seen$queries <- c(seen$queries, list(httr2::url_parse(req$url)$query))
    mock_json(
      '{"hitCount":1,"resultList":{"result":[{"id":"1","source":"MED"}]}}'
    )
  }
}

test_that("by default the search sends no sort, so the order is Europe PMC's relevance order", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(europepmc_query_mock(seen))

  europepmc_search("NF1")
  europepmc_search("TP53", sort = "relevance")

  expect_false("sort" %in% names(seen$queries[[1]]))
  expect_false("sort" %in% names(seen$queries[[2]]))
  expect_identical(
    names(seen$queries[[1]]),
    c("query", "format", "resultType", "pageSize")
  )
  expect_identical(seen$queries[[1]]$pageSize, "15")
})

test_that("sort = date asks for the newest print publication date first", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(europepmc_query_mock(seen))

  europepmc_search("NF1", sort = "date")

  expect_identical(seen$queries[[1]]$sort, "P_PDATE_D desc")
})

test_that("a sort that is neither relevance nor date is refused before any request", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(europepmc_query_mock(seen))

  expect_error(europepmc_search("NF1", sort = "newest"), "should be one of")
  expect_error(
    europepmc_search("NF1", sort = "P_PDATE_D desc"),
    "should be one of"
  )
  expect_null(seen$queries)
})

# --- The limit ---------------------------------------------------------------

test_that("a limit outside 1 to 1000 is refused before any request", {
  # Europe PMC answers pageSize=0 or 1500 with HTTP 200 and an error body.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("{}")
  })

  expect_error(europepmc_search("NF1", limit = 0), "limit")
  expect_error(europepmc_search("NF1", limit = 1001), "1000")
  expect_error(europepmc_search("NF1", limit = 1500), "1000")
  expect_error(europepmc_search("NF1", limit = 2.5), "whole number")
  expect_error(europepmc_search("NF1", limit = NA), "limit")
  expect_error(europepmc_search("NF1", limit = "ten"), "limit")
  expect_error(europepmc_search("NF1", limit = c(5, 10)), "limit")
  expect_error(europepmc_search("NF1", limit = NULL), "limit")
  expect_identical(calls, 0L)
})

test_that("a limit of 1 or 1000 is sent as the page size", {
  reset_transport()
  sizes <- character()
  httr2::local_mocked_responses(function(req) {
    sizes <<- c(sizes, httr2::url_parse(req$url)$query$pageSize)
    mock_json(
      '{"hitCount":1,"resultList":{"result":[{"id":"1","source":"MED"}]}}'
    )
  })

  expect_true(europepmc_search("NF1", limit = 1)$ok)
  expect_true(europepmc_search("TP53", limit = 1000)$ok)
  expect_identical(sizes, c("1", "1000"))
})

test_that("a limit given as text that reads as a number is taken", {
  reset_transport()
  sizes <- character()
  httr2::local_mocked_responses(function(req) {
    sizes <<- c(sizes, httr2::url_parse(req$url)$query$pageSize)
    mock_json(
      '{"hitCount":1,"resultList":{"result":[{"id":"1","source":"MED"}]}}'
    )
  })

  expect_true(europepmc_search("NF1", limit = "15")$ok)
  expect_true(europepmc_search("TP53", limit = " 20 ")$ok)
  expect_true(europepmc_search("BRAF", limit = 25L)$ok)
  expect_identical(sizes, c("15", "20", "25"))
})

test_that("text that is no whole number from 1 to 1000 is refused as a limit", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("{}")
  })

  expect_error(europepmc_search("NF1", limit = "ten"), "limit")
  expect_error(europepmc_search("NF1", limit = ""), "limit")
  expect_error(europepmc_search("NF1", limit = "0"), "limit")
  expect_error(europepmc_search("NF1", limit = "1001"), "1000")
  expect_error(europepmc_search("NF1", limit = "2.5"), "whole number")
  expect_error(europepmc_search("NF1", limit = NA_character_), "limit")
  expect_error(europepmc_search("NF1", limit = c("5", "10")), "limit")
  expect_error(europepmc_search("NF1", limit = TRUE), "limit")
  expect_error(europepmc_search("NF1", limit = list(15)), "limit")
  expect_identical(calls, 0L)
})

# --- An error sent with HTTP 200 ---------------------------------------------

# The live answer to pageSize=1500, sent with HTTP 200.
europepmc_error_body <- paste0(
  '{"errCode":404,"errMsg":"Invalid page size provided. ',
  'Valid size is between 1 and 1000"}'
)

test_that("an error body from the search is an error, not rows of NA", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json(europepmc_error_body))

  res <- europepmc_search("NF1")

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "Invalid page size provided", fixed = TRUE)
  expect_match(res$detail, "404", fixed = TRUE)
})

test_that("an error body from the count is an error, not a missing count", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(
      '{"errCode":503,"errMsg":"Search service is temporarily unavailable. Please retry later."}'
    )
  })

  res <- europepmc_count("NF1")

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "temporarily unavailable", fixed = TRUE)
})

test_that("a blank query never reaches the network", {
  reset_transport()
  expect_identical(europepmc_search("")$status, "no_data")
  expect_identical(europepmc_count(NULL)$status, "no_data")
})

# --- One query per call ------------------------------------------------------

test_that("more than one query is refused before any request", {
  # Without the check, a vector fails inside httr2 with an error that does not
  # say what is wrong.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("{}")
  })

  expect_error(europepmc_search(c("NF1", "TP53")), "`query` expects one value")
  expect_error(europepmc_count(c("NF1", "TP53")), "`query` expects one value")
  expect_identical(calls, 0L)
})
