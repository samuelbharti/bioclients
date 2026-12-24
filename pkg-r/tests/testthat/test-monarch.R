# --- Recorded fixtures -------------------------------------------------------

test_that("the recorded Monarch disease search fixture parses as expected", {
  body <- read_fixture("monarch_search_marfan.json")
  out <- monarch_parse_search(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$id[1], "MONDO:0007947")
  expect_identical(out$name[1], "Marfan syndrome")
  expect_identical(out$category[1], "biolink:Disease")
})

test_that("the recorded Monarch association fixture parses as expected", {
  body <- read_fixture("monarch_disease_phenotype.json")
  out <- monarch_parse_associations(body)

  expect_identical(nrow(out), 2L)
  expect_identical(out$subject[1], "MONDO:0017309")
  expect_identical(out$object[1], "HP:0001653")
  expect_identical(out$object_label[1], "Mitral regurgitation")
  expect_identical(out$primary_knowledge_source[1], "infores:orphanet")
})

# --- Negated associations ----------------------------------------------------

test_that("the association columns keep their place and negated comes last", {
  body <- read_fixture("monarch_associations_miyoshi.json")
  out <- monarch_parse_associations(body)

  expect_named(
    out,
    c(
      "subject",
      "subject_label",
      "subject_category",
      "predicate",
      "object",
      "object_label",
      "object_category",
      "primary_knowledge_source",
      "knowledge_level",
      "publications",
      "negated"
    )
  )
})

test_that("an association Monarch marks as negated is flagged", {
  # Orphanet lists phenotypes that are excluded in a disease. Monarch sends
  # them as has_phenotype with negated true, so the predicate alone reads as
  # a phenotype the disease has.
  body <- read_fixture("monarch_associations_miyoshi.json")
  out <- monarch_parse_associations(body)

  expect_type(out$negated, "logical")
  expect_identical(out$negated, c(FALSE, FALSE, TRUE, TRUE))
  expect_identical(out$object[out$negated], c("HP:0001626", "HP:0002747"))
  expect_identical(
    unique(out$predicate[out$negated]),
    "biolink:has_phenotype"
  )
})

test_that("negated is FALSE when the field is null or absent", {
  # The first record of this fixture sends null.
  sent_null <- read_fixture("monarch_associations_miyoshi.json")
  expect_null(sent_null$items[[1]]$negated)
  expect_false(monarch_parse_associations(sent_null)$negated[1])

  absent <- monarch_parse_associations(read_fixture(
    "monarch_disease_phenotype.json"
  ))
  expect_identical(absent$negated, c(FALSE, FALSE))
})

test_that("gene phenotypes carry the negated column too", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"total":1,"items":[{"object":"HP:1","negated":true}]}')
  })

  out <- biohttp::body_or_null(monarch_gene_phenotypes("11998"))

  expect_identical(out$associations$negated, TRUE)
})

# --- Trap: a gene symbol is not unique across species ------------------------

test_that("a gene search returns the orthologs under the same symbol", {
  # FBN1 returns the human gene and then the chicken and dog orthologs, all
  # three named FBN1. Taking the first result is right here and wrong in
  # general, so the taxon has to be on the row.
  body <- read_fixture("monarch_search_fbn1.json")
  out <- monarch_parse_search(body)

  expect_identical(out$name, c("FBN1", "FBN1", "FBN1"))
  expect_identical(
    out$taxon,
    c("Homo sapiens", "Gallus gallus", "Canis lupus familiaris")
  )
  expect_identical(out$id[1], "HGNC:3603")
})

test_that("a disease match has no taxon instead of a wrong one", {
  body <- read_fixture("monarch_search_marfan.json")
  expect_true(all(is.na(monarch_parse_search(body)$taxon)))
})

# --- The readable gloss ------------------------------------------------------

test_that("a gene falls back to full_name and a disease uses description", {
  # They are different fields, and a parser reading only one leaves half the
  # results with no description at all.
  gene <- read_fixture("monarch_search_fbn1.json")
  expect_identical(monarch_parse_search(gene)$description[1], "fibrillin 1")

  disease <- read_fixture("monarch_search_marfan.json")
  expect_false(is.na(monarch_parse_search(disease)$description[1]))
})

# --- Publications ------------------------------------------------------------

test_that("publications is a list column that survives null and an array", {
  # The fixture sends null; the gene-phenotype fixture sends an array. A parser
  # assuming either shape breaks on the other.
  none <- monarch_parse_associations(read_fixture(
    "monarch_disease_phenotype.json"
  ))
  expect_type(none$publications, "list")
  expect_identical(none$publications[[1]], character())

  some <- monarch_parse_associations(read_fixture(
    "monarch_phenotypes_tp53.json"
  ))
  expect_identical(some$publications[[1]], "PMID:30146126")
})

test_that("an association list can be passed without its wrapper", {
  items <- list(list(subject = "A", predicate = "p", object = "B"))
  expect_identical(nrow(monarch_parse_associations(items)), 1L)
})

test_that("no items is NULL for both parsers", {
  expect_null(monarch_parse_search(list(items = list())))
  expect_null(monarch_parse_associations(list(items = list())))
  expect_null(monarch_parse_search(list()))
})

test_that("items null or absent is no rows, not a row per top-level key", {
  # If a body with "items": null fell back to the whole body, each top-level
  # key, such as total, would become a row of NA.
  skip_if_not_installed("jsonlite")
  null_items <- jsonlite::fromJSON(
    '{"total":0,"limit":20,"offset":0,"items":null}',
    simplifyVector = FALSE
  )
  expect_null(monarch_parse_associations(null_items))
  expect_null(monarch_parse_associations(list(total = 0L, limit = 20L)))
  expect_null(monarch_parse_associations(NULL))
})

test_that("an association response with items null is no_data", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"total":0,"limit":20,"offset":0,"items":null}')
  })

  expect_identical(monarch_associations("MONDO:0007947")$status, "no_data")
  expect_identical(monarch_gene_phenotypes("11998")$status, "no_data")
})

# --- The HGNC CURIE ----------------------------------------------------------

test_that("an HGNC id is normalised to the CURIE Monarch expects", {
  # MyGene returns bare digits; Monarch's path wants HGNC:11998.
  expect_identical(monarch_hgnc_id("11998"), "HGNC:11998")
  expect_identical(monarch_hgnc_id("HGNC:11998"), "HGNC:11998")
  expect_identical(monarch_hgnc_id("hgnc:11998"), "HGNC:11998")
  expect_identical(monarch_hgnc_id(" 11998 "), "HGNC:11998")
})

test_that("anything that is not an HGNC id is refused", {
  # It goes into a URL path, so a symbol here would request some other entity.
  expect_null(monarch_hgnc_id("TP53"))
  expect_null(monarch_hgnc_id(""))
  expect_null(monarch_hgnc_id(NULL))
  expect_null(monarch_hgnc_id("11998/../../x"))
})

test_that("more than one HGNC id is refused before any request", {
  # Without the check it stops with "the condition has length > 1".
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"total":0,"items":[]}')
  })

  expect_error(monarch_hgnc_id(c("11998", "1100")), "one value")
  expect_error(monarch_gene_phenotypes(c("11998", "1100")), "one value")
  expect_identical(calls, 0L)
})

test_that("more than one search text or entity is refused before any request", {
  # Without the check, both stop inside httr2 with an error about vector
  # lengths that does not name the argument.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"total":0,"items":[]}')
  })

  expect_error(monarch_search(c("FBN1", "TP53")), "`text` expects one value")
  expect_error(
    monarch_associations(c("MONDO:0007947", "MONDO:0017309")),
    "`entity` expects one value"
  )
  expect_identical(calls, 0L)
})

# --- The client half ---------------------------------------------------------

test_that("search reports Monarch's own total, not the page size", {
  # The fixture shows 3 of 26. Presenting 3 as everything would be wrong.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"total":26,"items":[{"id":"MONDO:1","name":"X"}]}')
  })

  out <- biohttp::body_or_null(monarch_search("Marfan syndrome"))

  expect_identical(out$total, 26L)
  expect_identical(nrow(out$matches), 1L)
})

test_that("the association end is the parameter that changes", {
  # subject= and object= are the two directions of the same edge.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('{"items":[{"subject":"A","object":"B"}]}')
  })

  monarch_associations("MONDO:0007947", end = "subject")
  monarch_associations("MONDO:0007947", end = "object")

  expect_match(urls[1], "subject=MONDO", fixed = TRUE)
  expect_match(urls[2], "object=MONDO", fixed = TRUE)
})

test_that("an unknown end is refused, not sent", {
  reset_transport()
  expect_error(monarch_associations("MONDO:1", end = "predicate"))
})

test_that("the CURIE colon reaches Monarch unencoded", {
  # Both path segments are CURIEs, and Monarch wants the colon verbatim, not
  # as %3A. This pins that the request builder leaves it alone.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"total":48,"items":[{"object":"HP:1"}]}')
  })

  monarch_gene_phenotypes("11998")

  expect_match(url, "entity/HGNC:11998/", fixed = TRUE)
  expect_match(url, "biolink:GeneToPhenotypicFeatureAssociation", fixed = TRUE)
  expect_false(grepl("%3A", url, fixed = TRUE))
})

test_that("a gene with no HGNC id never reaches the network", {
  reset_transport()
  res <- monarch_gene_phenotypes("TP53")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "HGNC")
})

test_that("blank input is no_data for every entry point", {
  reset_transport()
  expect_identical(monarch_search("")$status, "no_data")
  expect_identical(monarch_associations("")$status, "no_data")
  expect_identical(monarch_gene_phenotypes(NULL)$status, "no_data")
})

# --- Paging the associations -------------------------------------------------

# A Monarch association route that holds `total` records and serves them by
# limit and offset. `seen` collects the offset of each request.
monarch_page_mock <- function(total, seen, fail_offset = NULL, drop = 0L) {
  function(req) {
    query <- httr2::url_parse(req$url)$query
    limit <- as.integer(query$limit)
    offset <- as.integer(query$offset %||% 0L)
    seen$offsets <- c(seen$offsets, offset)
    if (!is.null(fail_offset) && offset == fail_offset) {
      return(mock_json('{"detail":"Not Found"}', status = 404L))
    }
    ids <- seq_len(total)
    ids <- ids[ids > offset & ids <= offset + limit]
    if (offset > 0L && drop > 0L) {
      ids <- utils::head(ids, -drop)
    }
    items <- paste0(
      '{"id":"uuid:',
      ids,
      '","subject":"MONDO:1","object":"HP:',
      ids,
      '"}',
      collapse = ","
    )
    mock_json(paste0(
      '{"limit":',
      limit,
      ',"offset":',
      offset,
      ',"total":',
      total,
      ',"items":[',
      if (length(ids) > 0) items else "",
      "]}"
    ))
  }
}

test_that("the default reads one page of `limit` rows in one request", {
  # HGNC:11998 has 5066 associations as subject.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(monarch_page_mock(5066L, seen))

  res <- monarch_associations("HGNC:11998")
  short <- monarch_associations("HGNC:11998", limit = 50)

  expect_identical(seen$offsets, c(0L, 0L))
  expect_identical(res$status, "ok")
  expect_identical(nrow(biohttp::body_or_null(res)), 200L)
  expect_match(res$detail, "read 200 of 5066 associations", fixed = TRUE)
  expect_match(res$detail, "max_pages", fixed = TRUE)
  expect_identical(nrow(biohttp::body_or_null(short)), 50L)
  expect_match(short$detail, "read 50 of 5066 associations", fixed = TRUE)
})

test_that("a raised max_pages reads the pages after the first", {
  # The pages are `limit` rows each, at offsets 0, limit, 2 * limit.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(monarch_page_mock(5L, seen))

  res <- monarch_associations("MONDO:1", limit = 2, max_pages = 10)

  expect_identical(res$status, "ok")
  expect_identical(sort(seen$offsets), c(0L, 2L, 4L))
  expect_identical(
    biohttp::body_or_null(res)$object,
    paste0("HP:", 1:5)
  )
  expect_null(res$detail)
})

test_that("a total that fits on one page is one request", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(monarch_page_mock(66L, seen))

  res <- monarch_associations("MONDO:0009685")

  expect_identical(seen$offsets, 0L)
  expect_identical(nrow(biohttp::body_or_null(res)), 66L)
  expect_null(res$detail)
})

test_that("max_pages stops the paging and detail gives rows read and the total", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(monarch_page_mock(18575L, seen))

  res <- monarch_associations("HP:0001250", end = "object", max_pages = 2)

  expect_identical(res$status, "ok")
  expect_identical(sort(seen$offsets), c(0L, 200L))
  expect_identical(nrow(biohttp::body_or_null(res)), 400L)
  expect_match(res$detail, "read 400 of 18575 associations", fixed = TRUE)
  expect_match(res$detail, "max_pages", fixed = TRUE)
})

test_that("a later page that fails makes the whole call fail", {
  # A 404 on a later page is a lost page. The first page had rows, so it is
  # an error and never no_data.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(monarch_page_mock(5L, seen, fail_offset = 2L))

  res <- monarch_associations("MONDO:1", limit = 2, max_pages = 10)

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "page 2", fixed = TRUE)
})

test_that("fewer rows than the total promises is an error", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(monarch_page_mock(6L, seen, drop = 1L))

  res <- monarch_associations("MONDO:1", limit = 2, max_pages = 10)

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "4 associations", fixed = TRUE)
})

test_that("the same association on two pages is an error", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"total":4,"items":[',
      '{"id":"uuid:1","object":"HP:1"},{"id":"uuid:2","object":"HP:2"}]}'
    ))
  })

  res <- monarch_associations("MONDO:1", limit = 2, max_pages = 2)

  expect_identical(res$status, "error")
  expect_match(res$detail, "two pages", fixed = TRUE)
})

test_that("a page size outside 1 to 500 is refused before any request", {
  # Monarch answers HTTP 422 to limit=1000.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"total":0,"items":[]}')
  })

  expect_error(monarch_associations("MONDO:1", limit = 1000), "limit")
  expect_error(monarch_associations("MONDO:1", limit = 0), "limit")
  expect_error(monarch_associations("MONDO:1", limit = "1000"), "limit")
  expect_error(monarch_associations("MONDO:1", limit = "many"), "limit")
  expect_error(monarch_associations("MONDO:1", limit = c(5, 10)), "limit")
  expect_error(monarch_associations("MONDO:1", limit = TRUE), "limit")
  expect_error(monarch_associations("MONDO:1", max_pages = 0), "max_pages")
  expect_error(monarch_associations("MONDO:1", max_pages = "all"), "max_pages")
  expect_identical(calls, 0L)
})

test_that("limit and max_pages given as text are read as numbers", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(monarch_page_mock(5L, seen))

  res <- monarch_associations("MONDO:1", limit = "2", max_pages = "2")

  expect_identical(res$status, "ok")
  expect_identical(sort(seen$offsets), c(0L, 2L))
  expect_identical(nrow(biohttp::body_or_null(res)), 4L)
  expect_match(res$detail, "read 4 of 5 associations", fixed = TRUE)
})
