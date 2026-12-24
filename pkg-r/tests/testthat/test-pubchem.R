# --- The parser on recorded responses ---------------------------------------

test_that("a name with one match parses to one compound", {
  out <- pubchem_parse_properties(read_fixture("pubchem_name_imatinib.json"))

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 1L)
  expect_identical(out$cid, 5291L)
  expect_identical(out$title, "Imatinib")
  expect_identical(out$molecular_formula, "C29H31N7O")
  expect_identical(out$inchikey, "KTUFNOKKBVMGRW-UHFFFAOYSA-N")
  expect_match(out$iupac_name, "benzamide$")
  expect_match(out$smiles, "^CC1=C")
  expect_identical(
    out$source_url,
    "https://pubchem.ncbi.nlm.nih.gov/compound/5291"
  )
})

test_that("a name with several matches keeps PubChem's order", {
  out <- pubchem_parse_properties(read_fixture("pubchem_name_heme.json"))

  expect_identical(nrow(out), 6L)
  expect_identical(out$cid[1:2], c(26945L, 4973L))
  expect_identical(out$title[1:2], c("Hemin", "Heme"))
})

test_that("the Fault body of an unknown name is NULL, not an error", {
  body <- read_fixture("pubchem_name_notfound.json")

  expect_identical(body$Fault$Code, "PUGREST.NotFound")
  expect_null(pubchem_parse_properties(body))
  expect_null(pubchem_parse_properties(list()))
  expect_null(pubchem_parse_properties(NULL))
})

# --- Quirk: MolecularWeight is a string --------------------------------------

test_that("the molecular weight comes back as a number", {
  # PubChem sends "493.6" in quotes. Read as it comes, the column would be
  # character and could not be compared or summed.
  body <- read_fixture("pubchem_name_imatinib.json")
  expect_type(body$PropertyTable$Properties[[1]]$MolecularWeight, "character")

  out <- pubchem_parse_properties(body)

  expect_type(out$molecular_weight, "double")
  expect_identical(out$molecular_weight, 493.6)
})

# --- Quirk: CanonicalSMILES and IsomericSMILES are old names -----------------

test_that("the old SMILES tags are answered under the new keys", {
  # Recorded from a request for CanonicalSMILES and IsomericSMILES. PubChem
  # answered with ConnectivitySMILES and SMILES, so a parser reading the old
  # keys would get NA.
  body <- read_fixture("pubchem_old_smiles_names.json")
  record <- body$PropertyTable$Properties[[1]]
  expect_null(record$CanonicalSMILES)
  expect_null(record$IsomericSMILES)

  out <- pubchem_parse_properties(body)

  expect_identical(out$connectivity_smiles, "C(C1C(C(C(C(O1)O)O)O)O)O")
  expect_identical(out$smiles, "C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O")
})

test_that("a body that carries the old keys is still read", {
  body <- list(
    PropertyTable = list(
      Properties = list(
        list(CID = 1L, CanonicalSMILES = "CC", IsomericSMILES = "[13CH3]C"),
        list(CID = 2L, ConnectivitySMILES = "CO", SMILES = "CO")
      )
    )
  )

  out <- pubchem_parse_properties(body)

  expect_identical(out$connectivity_smiles, c("CC", "CO"))
  expect_identical(out$smiles, c("[13CH3]C", "CO"))
})

test_that("the client asks for the current SMILES tags", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json(read_fixture_text("pubchem_name_imatinib.json"))
  })

  pubchem_compounds("imatinib")

  # httr2 writes the commas in the path as %2C, which PubChem accepts.
  url <- utils::URLdecode(url)
  expect_match(url, "SMILES,ConnectivitySMILES", fixed = TRUE)
  expect_no_match(url, "CanonicalSMILES", fixed = TRUE)
  expect_no_match(url, "IsomericSMILES", fixed = TRUE)
})

# --- Quirk: an unknown CID is echoed, not dropped ---------------------------

test_that("a record that holds only its CID is dropped", {
  # Recorded for 5291, 999999999 and 5793. PubChem answered 200 and echoed the
  # unknown CID in its place with no properties.
  body <- read_fixture("pubchem_cids.json")
  expect_length(body$PropertyTable$Properties, 3L)
  expect_identical(names(body$PropertyTable$Properties[[2]]), "CID")

  out <- pubchem_parse_properties(body)

  expect_identical(out$cid, c(5291L, 5793L))
  expect_false(anyNA(out$title))
})

test_that("an echoed CID outside the 32-bit range is dropped", {
  # PubChem echoes 2147483648 as -2147483648.
  body <- list(
    PropertyTable = list(
      Properties = list(
        list(CID = 2244L, Title = "Aspirin"),
        list(CID = -2147483648, Title = "wrapped")
      )
    )
  )

  expect_identical(pubchem_parse_properties(body)$cid, 2244L)
})

test_that("source_url names the compound on its own row", {
  body <- list(
    PropertyTable = list(
      Properties = list(
        list(CID = 1L, Title = "a"),
        list(CID = 2L),
        list(Title = "no cid"),
        list(CID = 3L, Title = "c")
      )
    )
  )
  out <- pubchem_parse_properties(body)

  expect_identical(out$cid, c(1L, 3L))
  expect_identical(basename(out$source_url), c("1", "3"))
  expect_identical(out$title, c("a", "c"))
})

# --- The client by name -----------------------------------------------------

# Answers a name request the way PubChem does: a recorded table for a name it
# knows and a 404 with a Fault body for any other. Records each name sent.
pubchem_name_mock <- function(seen) {
  function(req) {
    name <- httr2::url_parse(req$url)$query$name
    seen$names <- c(seen$names, name)
    switch(
      name,
      imatinib = mock_json(read_fixture_text("pubchem_name_imatinib.json")),
      heme = mock_json(read_fixture_text("pubchem_name_heme.json")),
      mock_json(read_fixture_text("pubchem_name_notfound.json"), status = 404L)
    )
  }
}

test_that("names come back one row per input, in input order", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(pubchem_name_mock(seen))

  res <- pubchem_compounds(
    c("heme", "imatinib", "  ", "notacompoundxyzq", "imatinib", NA)
  )

  expect_identical(res$status, "ok")
  out <- biohttp::body_or_null(res)
  expect_identical(
    out$query,
    c("heme", "imatinib", "  ", "notacompoundxyzq", "imatinib", NA)
  )
  expect_identical(out$cid, c(26945L, 5291L, NA, NA, 5291L, NA))
  expect_identical(out$status, c("ok", "ok", "no_data", "ok", "ok", "no_data"))
  expect_identical(
    names(out),
    c(
      "query",
      "cid",
      "title",
      "molecular_formula",
      "molecular_weight",
      "smiles",
      "connectivity_smiles",
      "inchikey",
      "iupac_name",
      "source_url",
      "n_matches",
      "status"
    )
  )
})

test_that("each distinct name is sent once, in the query string", {
  # PubChem takes one name per request. A repeat is not sent twice.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(pubchem_name_mock(seen))

  pubchem_compounds(c("imatinib", " imatinib ", "heme"))

  expect_setequal(seen$names, c("imatinib", "heme"))
  expect_length(seen$names, 2L)
})

test_that("a name with commas and slashes stays out of the path", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json(read_fixture_text("pubchem_name_imatinib.json"))
  })

  pubchem_compounds("2,4-dinitro/phenol x")

  parsed <- httr2::url_parse(url)
  expect_identical(parsed$query$name, "2,4-dinitro/phenol x")
  expect_identical(
    parsed$path,
    paste0("/rest/pug/compound/name/property/", PUBCHEM_PROPERTIES, "/JSON")
  )
})

# --- Quirk: a name can match several CIDs -----------------------------------

test_that("the first CID PubChem lists is kept and the matches are counted", {
  # "heme" matches six CIDs. PubChem lists Hemin first and Heme second. The
  # first is PubChem's best match, so it is kept, and n_matches says there
  # were six.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(pubchem_name_mock(seen))

  out <- biohttp::body_or_null(pubchem_compounds(c("heme", "imatinib")))

  expect_identical(out$cid, c(26945L, 5291L))
  expect_identical(out$title, c("Hemin", "Imatinib"))
  expect_identical(out$n_matches, c(6L, 1L))
})

# --- Quirk: an unknown name is a 404 ----------------------------------------

test_that("a 404 for a name is a miss, not a failed request", {
  # biohttp reads the 404 as no_data. It is PubChem's answer, so the row is
  # ok with no match, the same as an unknown CID.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(pubchem_name_mock(seen))

  res <- pubchem_compounds(c("notacompoundxyzq", "imatinib"))

  out <- biohttp::body_or_null(res)
  expect_identical(out$status, c("ok", "ok"))
  expect_identical(out$n_matches, c(0L, 1L))
  expect_true(is.na(out$cid[[1]]))
})

test_that("every name missing is still a table of misses", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(pubchem_name_mock(seen))

  res <- pubchem_compounds(c("nope1", "nope2"))

  expect_identical(res$status, "ok")
  out <- biohttp::body_or_null(res)
  expect_identical(out$n_matches, c(0L, 0L))
  expect_true(all(is.na(out$cid)))
})

# --- The client by CID ------------------------------------------------------

test_that("CIDs go out in one request and come back in input order", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json(read_fixture_text("pubchem_cids.json"))
  })

  res <- pubchem_compounds(c(5793, "CID:5291", "999999999"), type = "cid")

  expect_length(urls, 1L)
  parsed <- httr2::url_parse(urls[[1]])
  expect_identical(parsed$query$cid, "5793,5291,999999999")
  expect_match(parsed$path, "/compound/cid/property/", fixed = TRUE)
  out <- biohttp::body_or_null(res)
  expect_identical(out$query, c("5793", "CID:5291", "999999999"))
  expect_identical(out$cid, c(5793L, 5291L, NA))
  expect_identical(out$title, c("D-Glucose", "Imatinib", NA))
  expect_identical(out$n_matches, c(1L, 1L, 0L))
  expect_identical(out$status, c("ok", "ok", "ok"))
})

test_that("CID records are matched by CID, not by position", {
  # The recorded answer lists 5291, 999999999, 5793. Asked in another order,
  # each row still gets its own compound.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(read_fixture_text("pubchem_cids.json"))
  })

  out <- biohttp::body_or_null(
    pubchem_compounds(c("999999999", "5793", "5291", "5793"), type = "cid")
  )

  expect_identical(out$cid, c(NA, 5793L, 5291L, 5793L))
  expect_identical(
    out$inchikey,
    c(
      NA,
      "WQZGKKKJIJFFOK-GASJEMHNSA-N",
      "KTUFNOKKBVMGRW-UHFFFAOYSA-N",
      "WQZGKKKJIJFFOK-GASJEMHNSA-N"
    )
  )
})

# --- Quirk: one out-of-range CID fails the whole list -----------------------

test_that("a CID PubChem would refuse is never sent", {
  # PubChem answers 400 for a whole list that holds 0, a negative CID, or one
  # past the 32-bit range. The mock does the same, so sending one would turn
  # every row into a failure.
  reset_transport()
  sent <- NULL
  httr2::local_mocked_responses(function(req) {
    sent <<- httr2::url_parse(req$url)$query$cid
    ids <- as.numeric(strsplit(sent, ",", fixed = TRUE)[[1]])
    if (any(ids < 1 | ids > 2147483647)) {
      return(mock_json(
        paste0(
          '{"Fault":{"Code":"PUGREST.BadRequest",',
          '"Message":"Invalid ID, must be positive integer"}}'
        ),
        status = 400L
      ))
    }
    mock_json(read_fixture_text("pubchem_cids.json"))
  })

  res <- pubchem_compounds(
    c("5291", "0", "-5", "2147483648", "4294967296", "abc", "2244.5", "5793"),
    type = "cid"
  )

  expect_identical(sent, "5291,5793")
  out <- biohttp::body_or_null(res)
  expect_identical(
    out$status,
    c("ok", rep("no_data", 6), "ok")
  )
  expect_identical(out$cid, c(5291L, rep(NA, 6), 5793L))
})

test_that("a CID is read from a number or the forms people write", {
  expect_identical(pubchem_clean_cid(2244), "2244")
  expect_identical(pubchem_clean_cid(2244L), "2244")
  expect_identical(pubchem_clean_cid(" CID 2244 "), "2244")
  expect_identical(pubchem_clean_cid("cid:2244"), "2244")
  expect_identical(pubchem_clean_cid("002244"), "2244")
  expect_identical(pubchem_clean_cid(2147483647), "2147483647")
  expect_identical(pubchem_clean_cid(1e6), "1000000")
  expect_identical(pubchem_clean_cid(2244.5), NA_character_)
  expect_identical(pubchem_clean_cid(1234567.6), NA_character_)
  expect_identical(pubchem_clean_cid(Inf), NA_character_)
  expect_identical(pubchem_clean_cid("2244; DROP"), NA_character_)
  expect_identical(pubchem_clean_cid(NA), NA_character_)
  expect_identical(pubchem_query_label(1e6), "1000000")
  expect_identical(pubchem_query_label(1234567.6), "1234567.6")
})

test_that("a 7-digit CID with a fraction is never sent", {
  # Written with 7 significant digits, 1234567.6 is 1234568, a whole CID of
  # a different compound.
  reset_transport()
  sent <- NULL
  httr2::local_mocked_responses(function(req) {
    sent <<- httr2::url_parse(req$url)$query$cid
    mock_json(read_fixture_text("pubchem_cids.json"))
  })

  out <- biohttp::body_or_null(
    pubchem_compounds(c(5291, 1234567.6, 5793), type = "cid")
  )

  expect_identical(sent, "5291,5793")
  expect_identical(out$query, c("5291", "1234567.6", "5793"))
  expect_identical(out$status, c("ok", "no_data", "ok"))
  expect_identical(out$cid, c(5291L, NA, 5793L))
})

test_that("numeric ids without type = \"cid\" are refused before any request", {
  # Sent as names, they would go out as the text "2244" and "1e+05".
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    stop("no request should be made")
  })

  expect_error(pubchem_compounds(2244), "type = \"cid\"", fixed = TRUE)
  expect_error(
    pubchem_compounds(c(1e5, 2244L), type = "name"),
    "type = \"cid\"",
    fixed = TRUE
  )
  expect_error(
    pubchem_compounds(list("glucose", 1e5)),
    "type = \"cid\"",
    fixed = TRUE
  )
})

# --- Quirk: a long CID list is refused with HTTP 414 ------------------------

test_that("a long CID list is split into chunks", {
  reset_transport()
  sent <- character()
  httr2::local_mocked_responses(function(req) {
    sent <<- c(sent, httr2::url_parse(req$url)$query$cid)
    mock_json('{"PropertyTable":{"Properties":[]}}')
  })

  out <- biohttp::body_or_null(
    pubchem_compounds(1:5, type = "cid", chunk_size = 2)
  )

  expect_setequal(sent, c("1,2", "3,4", "5"))
  expect_identical(nrow(out), 5L)
  expect_identical(PUBCHEM_CID_CHUNK, 200L)
})

test_that("a chunk size past the URL limit is refused before any request", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    stop("no request should be made")
  })

  expect_error(
    pubchem_compounds(1, type = "cid", chunk_size = 501),
    "chunk_size"
  )
  expect_error(pubchem_compounds(1, type = "cid", chunk_size = 0), "chunk_size")
  expect_error(
    pubchem_compounds(1, type = "cid", chunk_size = "a"),
    "chunk_size"
  )
  expect_error(
    pubchem_compounds("glucose", type = "smiles"),
    "should be one of"
  )
})

# --- The whole table ---------------------------------------------------------

# The table pubchem_compounds() returns, put together one input at a time:
# for each input its parsed record or a row of NA, with `query` in front and
# `n_matches` and `status` behind, and the rows bound at the end.
# `hits` maps a sent name or CID to list(row =, n_matches =, status =), and
# `keys` is the name or CID each input was sent as, NA for one never sent.
pubchem_rowwise_table <- function(ids, keys, hits) {
  rows <- lapply(seq_along(keys), function(i) {
    hit <- if (is.na(keys[[i]])) NULL else hits[[keys[[i]]]]
    row <- hit$row %||% pubchem_empty_row()
    row <- tibble::add_column(
      row,
      query = pubchem_query_label(ids[[i]]),
      .before = 1
    )
    row$n_matches <- if (is.null(hit)) NA_integer_ else hit$n_matches
    row$status <- if (is.null(hit)) "no_data" else hit$status
    row
  })
  do.call(rbind, rows)
}

test_that("the name table equals the rows put together one input at a time", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(pubchem_name_mock(seen))
  ids <- c("heme", "imatinib", "  ", "notacompoundxyzq", "imatinib", NA)

  out <- biohttp::body_or_null(pubchem_compounds(ids))

  heme <- pubchem_parse_properties(read_fixture("pubchem_name_heme.json"))
  imatinib <- pubchem_parse_properties(read_fixture(
    "pubchem_name_imatinib.json"
  ))
  expected <- pubchem_rowwise_table(
    ids,
    keys = c("heme", "imatinib", NA, "notacompoundxyzq", "imatinib", NA),
    hits = list(
      heme = list(row = heme[1, ], n_matches = 6L, status = "ok"),
      imatinib = list(row = imatinib[1, ], n_matches = 1L, status = "ok"),
      notacompoundxyzq = list(row = NULL, n_matches = 0L, status = "ok")
    )
  )
  expect_identical(out, expected)
  expect_identical(
    vapply(out, typeof, character(1), USE.NAMES = FALSE),
    c(
      "character",
      "integer",
      "character",
      "character",
      "double",
      "character",
      "character",
      "character",
      "character",
      "character",
      "integer",
      "character"
    )
  )
})

test_that("the CID table equals the rows put together one input at a time", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(read_fixture_text("pubchem_cids.json"))
  })
  ids <- list("999999999", 5793, "CID:5291", "5793", NA, "abc", 0)

  out <- biohttp::body_or_null(pubchem_compounds(ids, type = "cid"))

  parsed <- pubchem_parse_properties(read_fixture("pubchem_cids.json"))
  hit <- function(cid) {
    list(row = parsed[parsed$cid == cid, ], n_matches = 1L, status = "ok")
  }
  expected <- pubchem_rowwise_table(
    ids,
    keys = c("999999999", "5793", "5291", "5793", NA, NA, NA),
    hits = list(
      "999999999" = list(row = NULL, n_matches = 0L, status = "ok"),
      "5793" = hit(5793L),
      "5291" = hit(5291L)
    )
  )
  expect_identical(out, expected)
  expect_identical(out$query[c(2, 7)], c("5793", "0"))
})

test_that("a failed chunk in the CID table equals the rows put together", {
  reset_transport()
  withr::local_envvar(BIOHTTP_RATELIMIT_DEFAULT_PAUSE = "0")
  withr::defer(reset_transport())
  httr2::local_mocked_responses(function(req) {
    sent <- httr2::url_parse(req$url)$query$cid
    if (grepl("5793", sent, fixed = TRUE)) {
      return(httr2::response(status_code = 503L))
    }
    mock_json(read_fixture_text("pubchem_cids.json"))
  })
  ids <- c("5291", "999999999", "5793")

  out <- biohttp::body_or_null(pubchem_compounds(
    ids,
    type = "cid",
    chunk_size = 2,
    max_tries = 1
  ))

  parsed <- pubchem_parse_properties(read_fixture("pubchem_cids.json"))
  expected <- pubchem_rowwise_table(
    ids,
    keys = ids,
    hits = list(
      "5291" = list(
        row = parsed[parsed$cid == 5291L, ],
        n_matches = 1L,
        status = "ok"
      ),
      "999999999" = list(row = NULL, n_matches = 0L, status = "ok"),
      "5793" = list(row = NULL, n_matches = NA_integer_, status = "error")
    )
  )
  expect_identical(out, expected)
})

# --- Failed requests --------------------------------------------------------

test_that("a failed chunk is rows of NA with the failing status", {
  reset_transport()
  withr::local_envvar(BIOHTTP_RATELIMIT_DEFAULT_PAUSE = "0")
  withr::defer(reset_transport())
  httr2::local_mocked_responses(function(req) {
    sent <- httr2::url_parse(req$url)$query$cid
    if (grepl("5793", sent, fixed = TRUE)) {
      return(httr2::response(status_code = 503L))
    }
    mock_json(read_fixture_text("pubchem_cids.json"))
  })

  res <- pubchem_compounds(
    c("5291", "999999999", "5793"),
    type = "cid",
    chunk_size = 2,
    max_tries = 1
  )

  expect_identical(res$status, "ok")
  out <- biohttp::body_or_null(res)
  expect_identical(out$status, c("ok", "ok", "error"))
  expect_identical(out$n_matches, c(1L, 0L, NA))
  expect_identical(out$cid, c(5291L, NA, NA))
})

test_that("a failed name request is not a miss", {
  reset_transport()
  withr::local_envvar(BIOHTTP_RATELIMIT_DEFAULT_PAUSE = "0")
  withr::defer(reset_transport())
  httr2::local_mocked_responses(function(req) {
    name <- httr2::url_parse(req$url)$query$name
    if (identical(name, "heme")) {
      return(httr2::response(status_code = 503L))
    }
    mock_json(read_fixture_text("pubchem_name_imatinib.json"))
  })

  out <- biohttp::body_or_null(
    pubchem_compounds(c("imatinib", "heme"), max_tries = 1)
  )

  expect_identical(out$status, c("ok", "error"))
  expect_identical(out$n_matches, c(1L, NA))
})

test_that("when every request fails the envelope passes straight through", {
  reset_transport()
  withr::local_envvar(BIOHTTP_RATELIMIT_DEFAULT_PAUSE = "0")
  withr::defer(reset_transport())
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 503L)
  })

  res <- pubchem_compounds(c("glucose", "imatinib"), max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$http, 503L)
  expect_identical(res$source, "PubChem")
})

test_that("when every CID chunk fails the envelope passes straight through", {
  reset_transport()
  withr::local_envvar(BIOHTTP_RATELIMIT_DEFAULT_PAUSE = "0")
  withr::defer(reset_transport())
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    httr2::response(status_code = 503L)
  })

  res <- pubchem_compounds(
    c(5291, 5793, 2244),
    type = "cid",
    chunk_size = 2,
    max_tries = 1
  )

  expect_identical(calls, 2L)
  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$http, 503L)
  expect_identical(res$source, "PubChem")
  expect_null(res$data)
})

test_that("no usable input is no_data and never reaches the network", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    stop("no request should be made")
  })

  expect_identical(pubchem_compounds(c("", NA, "  "))$status, "no_data")
  expect_identical(pubchem_compounds(NULL)$status, "no_data")
  expect_identical(pubchem_compounds(character())$status, "no_data")
  expect_identical(
    pubchem_compounds(c("abc", "0"), type = "cid")$status,
    "no_data"
  )
})

# --- Rate limit ---------------------------------------------------------------

test_that("the default throttle is PubChem's 5 requests a second", {
  expect_identical(PUBCHEM_THROTTLE, list(capacity = 5, fill_time_s = 1))
  expect_identical(formals(pubchem_compounds)$throttle, quote(PUBCHEM_THROTTLE))
})

test_that("every request is throttled by default", {
  reset_transport()
  realms <- character()
  httr2::local_mocked_responses(function(req) {
    realms <<- c(realms, req$policies$throttle_realm %||% NA_character_)
    mock_json(read_fixture_text("pubchem_name_imatinib.json"))
  })

  pubchem_compounds(c("imatinib", "glucose"))
  pubchem_compounds(5291, type = "cid")

  expect_length(realms, 3L)
  expect_false(anyNA(realms))
})

test_that("a caller can supply its own throttle", {
  reset_transport()
  realm <- NULL
  httr2::local_mocked_responses(function(req) {
    realm <<- req$policies$throttle_realm
    mock_json(read_fixture_text("pubchem_name_imatinib.json"))
  })

  pubchem_compounds(
    "imatinib",
    throttle = list(capacity = 1, fill_time_s = 1, realm = "mine")
  )

  expect_identical(realm, "mine")
})
