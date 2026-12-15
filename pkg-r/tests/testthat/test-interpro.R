# The fixtures were recorded live from the InterPro API (release 111.0) with
# the client's own path: interpro_p15056.json at page_size=200, and the two
# page fixtures at page_size=6, the second fetched with the cursor from the
# first page's `next`.

# A mock that answers the first request with page 1 and any request carrying a
# cursor with page 2, and keeps every URL asked for.
two_page_mock <- function(env) {
  page1 <- paste(
    readLines(
      test_path("fixtures", "interpro_p15056_page1.json"),
      warn = FALSE
    ),
    collapse = "\n"
  )
  page2 <- paste(
    readLines(
      test_path("fixtures", "interpro_p15056_page2.json"),
      warn = FALSE
    ),
    collapse = "\n"
  )
  function(req) {
    env$urls <- c(env$urls, req$url)
    if (grepl("cursor=", req$url, fixed = TRUE)) {
      mock_json(page2)
    } else {
      mock_json(page1)
    }
  }
}

# --- The parser on a recorded response ---------------------------------------

test_that("the recorded BRAF response parses as expected", {
  out <- interpro_parse_entries(read_fixture("interpro_p15056.json"))

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 11L)
  expect_named(
    out,
    c(
      "interpro_id",
      "name",
      "type",
      "member_databases",
      "signatures",
      "start",
      "end",
      "n_locations",
      "locations",
      "protein_length",
      "source_url"
    )
  )
  kinase <- out[out$interpro_id == "IPR000719", ]
  expect_identical(kinase$name, "Protein kinase domain")
  expect_identical(kinase$type, "domain")
  expect_identical(kinase$member_databases, "pfam, profile, smart")
  expect_identical(kinase$signatures, "PF00069, PS50011, SM00220")
  expect_identical(kinase$start, 457L)
  expect_identical(kinase$end, 717L)
  expect_identical(kinase$n_locations, 1L)
  expect_identical(kinase$locations, "457-717")
  expect_identical(kinase$protein_length, 766L)
  expect_identical(
    kinase$source_url,
    "https://www.ebi.ac.uk/interpro/entry/InterPro/IPR000719/"
  )
})

test_that("rows are sorted by start", {
  out <- interpro_parse_entries(read_fixture("interpro_p15056.json"))

  expect_false(is.unsorted(out$start))
  expect_identical(out$interpro_id[1], "IPR003116")
})

test_that("the type is kept as InterPro writes it", {
  # InterPro writes the multi-word types in snake case, and they are kept so
  # they still match its own `type` filter.
  out <- interpro_parse_entries(read_fixture("interpro_p15056.json"))

  expect_setequal(
    unique(out$type),
    c(
      "domain",
      "homologous_superfamily",
      "family",
      "binding_site",
      "active_site"
    )
  )
})

# --- Quirk: one entry can sit at several places, in several pieces ------------

test_that("an entry at three locations is one row that lists all three", {
  # IPR020454 sits on BRAF at 232-246, 248-268 and 269-281. Reading only the
  # first location would put it at 232-246.
  out <- interpro_parse_entries(read_fixture("interpro_p15056.json"))
  row <- out[out$interpro_id == "IPR020454", ]

  expect_identical(nrow(row), 1L)
  expect_identical(row$n_locations, 3L)
  expect_identical(row$start, 232L)
  expect_identical(row$end, 281L)
  expect_identical(row$locations, "232-246, 248-268, 269-281")
})

test_that("the fragments of a discontinuous location are joined with +", {
  # The shape of CATH-Gene3D G3DSA:3.20.20.60 on PKM (P14618): one location in
  # two fragments, then a second location.
  body <- list(
    results = list(list(
      metadata = list(accession = "IPR040442", name = "x", type = "domain"),
      proteins = list(list(
        protein_length = 531,
        entry_protein_locations = list(
          list(
            fragments = list(
              list(start = 220, end = 385, `dc-status` = "N_TERMINAL_DISC"),
              list(start = 47, end = 116, `dc-status` = "C_TERMINAL_DISC")
            )
          ),
          list(fragments = list(list(start = 400, end = 420)))
        )
      ))
    ))
  )
  out <- interpro_parse_entries(body)

  expect_identical(out$locations, "47-116+220-385, 400-420")
  expect_identical(out$n_locations, 2L)
  expect_identical(out$start, 47L)
  expect_identical(out$end, 420L)
})

test_that("locations are listed in sequence order whatever order they came in", {
  body <- list(
    results = list(list(
      metadata = list(accession = "IPR036918", name = "x", type = "domain"),
      proteins = list(list(
        entry_protein_locations = list(
          list(fragments = list(list(start = 386, end = 530))),
          list(fragments = list(list(start = 2, end = 46)))
        )
      ))
    ))
  )

  expect_identical(interpro_parse_entries(body)$locations, "2-46, 386-530")
})

test_that("an entry with no locations keeps its row, with NA positions", {
  body <- list(
    results = list(list(
      metadata = list(accession = "IPR000001", name = "x", type = "family"),
      proteins = list()
    ))
  )
  out <- interpro_parse_entries(body)

  expect_identical(out$interpro_id, "IPR000001")
  expect_identical(out$n_locations, 0L)
  expect_true(is.na(out$start))
  expect_true(is.na(out$locations))
  expect_true(is.na(out$protein_length))
})

# --- Quirk: the member databases are keys, not values ------------------------

test_that("database codes and signatures come from the names, sorted", {
  body <- list(
    results = list(list(
      metadata = list(
        accession = "IPR000719",
        name = "x",
        type = "domain",
        member_databases = list(
          smart = list(SM00220 = "a"),
          pfam = list(PF00069 = "b", PF00001 = "c")
        )
      )
    ))
  )
  out <- interpro_parse_entries(body)

  expect_identical(out$member_databases, "pfam, smart")
  expect_identical(out$signatures, "PF00001, PF00069, SM00220")
})

test_that("an entry with no member databases gets NA, not an empty string", {
  body <- list(
    results = list(list(
      metadata = list(
        accession = "IPR000001",
        name = "x",
        member_databases = NULL
      )
    ))
  )
  out <- interpro_parse_entries(body)

  expect_true(is.na(out$member_databases))
  expect_true(is.na(out$signatures))
})

# --- Empty answers and dropped records ----------------------------------------

test_that("no entries is NULL", {
  expect_null(interpro_parse_entries(NULL))
  expect_null(interpro_parse_entries(list()))
  expect_null(interpro_parse_entries(list(results = list())))
})

test_that("a record with no accession is dropped, and links stay on their row", {
  body <- list(
    results = list(
      list(metadata = list(accession = "IPR000002", name = "b")),
      list(metadata = list(name = "no accession")),
      list(metadata = list(accession = "", name = "blank")),
      list(metadata = list(accession = "IPR000001", name = "a"))
    )
  )
  out <- interpro_parse_entries(body)

  expect_setequal(out$interpro_id, c("IPR000001", "IPR000002"))
  expect_identical(basename(out$source_url), out$interpro_id)
  expect_identical(out$name[out$interpro_id == "IPR000001"], "a")
})

# --- The request -------------------------------------------------------------

test_that("the accession goes into the path, cleaned, with 200 a page", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"count":0,"next":null,"previous":null,"results":[]}')
  })

  interpro_entries(" p15056.255 ")

  expect_match(url, "entry/interpro/protein/uniprot/P15056/", fixed = TRUE)
  expect_match(url, "page_size=200", fixed = TRUE)
  expect_no_match(url, "cursor=", fixed = TRUE)
})

test_that("the request asks for HTTP/1.1", {
  # Over HTTP/2, libcurl rejects InterPro's 204 because it carries a
  # Content-Length, and biohttp records a transport failure. Three of those
  # open the breaker for www.ebi.ac.uk, which QuickGO shares.
  reset_transport()
  version <- NULL
  httr2::local_mocked_responses(function(req) {
    version <<- req$options$http_version
    httr2::response(status_code = 204L)
  })

  interpro_entries("XXXXXX")

  expect_identical(version, 2L)
})

test_that("the request goes through biohttp's transport and breaker", {
  # interpro_get() builds its own request to set the HTTP version. It has to
  # perform it through biohttp::perform(), or a transport failure would not
  # count toward the breaker for www.ebi.ac.uk. Three failures in a row open
  # it, and a fourth call is skipped.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    simpleError("Invalid HTTP header field was received")
  })

  for (i in 1:3) {
    res <- interpro_entries(paste0("P0000", i), max_tries = 1)
    expect_identical(res$status, "error")
  }
  expect_true(biohttp::breaker_open("www.ebi.ac.uk"))
  expect_identical(interpro_entries("P00004")$status, "skipped")
  expect_identical(calls, 3L)
  reset_transport()
})

# --- Quirk: no entries is a 204 with an empty body ---------------------------

test_that("a 204 is no_data, not an error", {
  # InterPro answers an accession it does not know with 204 No Content. biohttp
  # cannot read JSON from an empty body and calls it an error.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(
      status_code = 204L,
      headers = list(`content-type` = "application/json")
    )
  })

  res <- interpro_entries("P00000")

  expect_identical(res$status, "no_data")
  expect_identical(res$http, 204L)
  expect_match(res$detail, "no entries for P00000", fixed = TRUE)
})

test_that("an isoform's 204 says that only canonical sequences are listed", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    httr2::response(status_code = 204L)
  })

  res <- interpro_entries("P04637-2")

  expect_match(url, "uniprot/P04637-2/", fixed = TRUE)
  expect_identical(res$status, "no_data")
  expect_match(res$detail, "not isoforms", fixed = TRUE)
})

test_that("a page with an empty results list is no_data", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"count":0,"next":null,"previous":null,"results":[]}')
  })

  expect_identical(interpro_entries("P15056")$status, "no_data")
})

test_that("the recorded response comes back ok", {
  reset_transport()
  body <- paste(
    readLines(test_path("fixtures", "interpro_p15056.json"), warn = FALSE),
    collapse = "\n"
  )
  httr2::local_mocked_responses(function(req) mock_json(body))

  res <- interpro_entries("P15056")

  expect_identical(res$status, "ok")
  expect_identical(nrow(res$data), 11L)
  expect_null(res$detail)
})

# --- Quirk: the results come in pages, and a cursor names the next one -------

test_that("every page is read and the cursor from next is sent", {
  reset_transport()
  env <- new.env()
  httr2::local_mocked_responses(two_page_mock(env))

  res <- interpro_entries("P15056")

  expect_identical(res$status, "ok")
  expect_length(env$urls, 2L)
  expect_match(env$urls[2], "cursor=source%7Cs%7Cipr011009", fixed = TRUE)
  # The second request goes to the same host and path, not to the URL in next.
  expect_match(
    env$urls[2],
    "^https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/P15056/"
  )
  whole <- interpro_parse_entries(read_fixture("interpro_p15056.json"))
  expect_identical(res$data, whole)
})

test_that("max_pages stops the paging and the detail says the table is short", {
  reset_transport()
  env <- new.env()
  httr2::local_mocked_responses(two_page_mock(env))

  res <- interpro_entries("P15056", max_pages = 1)

  expect_identical(res$status, "ok")
  expect_length(env$urls, 1L)
  expect_identical(nrow(res$data), 6L)
  expect_match(res$detail, "read 6 of 11 entries", fixed = TRUE)
})

test_that("a next link with no cursor in it is an error", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(
      '{"count":2,"next":"https://www.ebi.ac.uk/interpro/api/x/?page=2",
        "results":[{"metadata":{"accession":"IPR000001"}}]}'
    )
  })

  res <- interpro_entries("P15056")

  expect_identical(res$status, "error")
  expect_match(res$detail, "no cursor", fixed = TRUE)
})

test_that("a next link that repeats a cursor is an error", {
  # A repeated cursor would serve the cached page again, and the table would
  # hold the same entries twice.
  reset_transport()
  urls <- NULL
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json(
      '{"count":50,
        "next":"https://www.ebi.ac.uk/interpro/api/x/?cursor=abc",
        "results":[{"metadata":{"accession":"IPR000001"}}]}'
    )
  })

  res <- interpro_entries("P15056")

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "abc", fixed = TRUE)
  expect_length(urls, 2L)
})

test_that("more entries than InterPro's count is an error", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    cursor <- httr2::url_parse(req$url)$query$cursor %||% "0"
    following <- as.integer(cursor) + 1L
    mock_json(sprintf(
      '{"count":2,
        "next":"https://www.ebi.ac.uk/interpro/api/x/?cursor=%d",
        "results":[{"metadata":{"accession":"IPR00000%d"}}]}',
      following,
      following
    ))
  })

  res <- interpro_entries("P15056")

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "count of 2", fixed = TRUE)
})

test_that("fewer entries than InterPro's count is an error", {
  # Page 1 links on and page 2 comes back empty, so one entry was lost.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (is.null(httr2::url_parse(req$url)$query$cursor)) {
      return(mock_json(
        '{"count":3,
          "next":"https://www.ebi.ac.uk/interpro/api/x/?cursor=a",
          "results":[{"metadata":{"accession":"IPR000001"}},
                     {"metadata":{"accession":"IPR000002"}}]}'
      ))
    }
    mock_json('{"count":3,"next":null,"results":[]}')
  })

  res <- interpro_entries("P15056")

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "fewer than its count of 3", fixed = TRUE)
})

# --- Quirk: a later page that fails is an error, even a 404 ------------------

test_that("a 404 on a later page is an error, not no_data", {
  # A cursor InterPro cannot read gets a 404, and biohttp calls a 404 no_data.
  # The first page had entries, so no_data would be wrong.
  reset_transport()
  page1 <- paste(
    readLines(
      test_path("fixtures", "interpro_p15056_page1.json"),
      warn = FALSE
    ),
    collapse = "\n"
  )
  httr2::local_mocked_responses(function(req) {
    if (grepl("cursor=", req$url, fixed = TRUE)) {
      return(mock_json('{"Error":"string index out of range"}', status = 404L))
    }
    mock_json(page1)
  })

  res <- interpro_entries("P15056")

  expect_identical(res$status, "error")
  expect_identical(res$http, 404L)
  expect_match(res$detail, "page 2", fixed = TRUE)
})

test_that("a 204 on a later page is an error, not no_data", {
  # A cursor past the last entry gets a 204. On the first page that means no
  # entries; on a later one the first page already had some.
  reset_transport()
  page1 <- paste(
    readLines(
      test_path("fixtures", "interpro_p15056_page1.json"),
      warn = FALSE
    ),
    collapse = "\n"
  )
  httr2::local_mocked_responses(function(req) {
    if (grepl("cursor=", req$url, fixed = TRUE)) {
      return(httr2::response(status_code = 204L))
    }
    mock_json(page1)
  })

  res <- interpro_entries("P15056")

  expect_identical(res$status, "error")
  expect_identical(res$http, 204L)
  expect_null(res$data)
})

test_that("a timeout on a later page stays a timeout", {
  reset_transport()
  page1 <- paste(
    readLines(
      test_path("fixtures", "interpro_p15056_page1.json"),
      warn = FALSE
    ),
    collapse = "\n"
  )
  httr2::local_mocked_responses(function(req) {
    if (grepl("cursor=", req$url, fixed = TRUE)) {
      return(httr2::response(status_code = 408L))
    }
    mock_json(page1)
  })

  res <- interpro_entries("P15056")

  expect_identical(res$status, "timeout")
  expect_null(res$data)
})

# --- Quirk: a body without results is not an empty answer --------------------

test_that("a body with no results field is an error, not no_data", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"detail":"Timed out waiting for a free Elasticsearch slot"}')
  })

  res <- interpro_entries("P15056")

  expect_identical(res$status, "error")
  expect_match(res$detail, "Elasticsearch slot", fixed = TRUE)
})

# --- Failures and caller errors ----------------------------------------------

test_that("a failed first request passes its envelope straight through", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 500L)
  })

  res <- interpro_entries("P15056", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$http, 500L)
  reset_transport()
})

test_that("no usable accession never reaches the network", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    stop("no request should be made")
  })

  expect_identical(interpro_entries("")$status, "no_data")
  expect_identical(interpro_entries(NULL)$status, "no_data")
  expect_identical(interpro_entries("P15056/../x")$status, "no_data")
})

test_that("several accessions or a bad max_pages stop before any request", {
  reset_transport()
  urls <- NULL
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('{"count":0,"next":null,"previous":null,"results":[]}')
  })

  expect_error(interpro_entries(c("P15056", "P04637")), "one value")
  expect_error(interpro_entries("P15056", max_pages = 0), "max_pages")
  expect_error(interpro_entries("P15056", max_pages = NA), "max_pages")
  # Text would be compared as text, and TRUE would stop after one page.
  expect_error(interpro_entries("P15056", max_pages = "10"), "max_pages")
  expect_error(interpro_entries("P15056", max_pages = TRUE), "max_pages")
  expect_error(interpro_entries("P15056", max_pages = c(1, 2)), "max_pages")
  expect_error(interpro_entries("P15056", max_pages = Inf), "max_pages")
  expect_error(interpro_entries("P15056", max_pages = 2.5), "max_pages")
  expect_null(urls)
})
