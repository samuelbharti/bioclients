# --- The recorded fixtures --------------------------------------------------

test_that("the recorded interaction-partners fixture parses as expected", {
  body <- read_fixture("string_tp53.json")
  out <- string_parse_partners(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$partner[1], "SFN")
  expect_equal(out$score[1], 0.999)
  expect_equal(out$experimental[1], 0.981)
  expect_equal(out$database[1], 0.75)
  expect_equal(out$textmining[1], 0.859)
  expect_equal(out$coexpression[1], 0)
})

test_that("matched is the last column and names the protein STRING used", {
  # Code that reads the table by position relies on partner to textmining
  # being first.
  out <- string_parse_partners(read_fixture("string_tp53.json"))

  expect_identical(
    names(out),
    c(
      "partner",
      "score",
      "experimental",
      "database",
      "coexpression",
      "textmining",
      "matched"
    )
  )
  expect_true(all(out$matched == "TP53"))
})

test_that("partners come back strongest first", {
  body <- read_fixture("string_tp53.json")
  out <- string_parse_partners(body)
  expect_true(all(diff(out$score) <= 0))
})

test_that("the recorded network fixture parses into edges", {
  body <- read_fixture("string_network.json")
  out <- string_parse_network(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 7L)
  # Edges run between any two members of the queried set, not all from one hub.
  expect_setequal(
    unique(c(out$gene_a, out$gene_b)),
    c("TP53", "SUZ12", "NF1", "EGFR", "CDKN2A")
  )
  expect_equal(
    out$score[out$gene_a == "TP53" & out$gene_b == "CDKN2A"],
    0.999
  )
  expect_equal(
    out$score[out$gene_a == "NF1" & out$gene_b == "CDKN2A"],
    0.772
  )
})

test_that("the recorded identifier-map fixture parses", {
  body <- read_fixture("string_ids.json")
  out <- string_parse_ids(body)

  expect_identical(nrow(out), 2L)
  expect_true("SEPTIN9" %in% out$query)
  expect_identical(out$preferred[out$query == "SEPTIN9"], "SEPT9")
})

# --- The renamed-gene trap ---------------------------------------------------

test_that("edges are translated back into the queried symbol space", {
  # STRING's preferredName lags HGNC. Query SEPTIN9 and the edges name SEPT9,
  # and the network endpoint does not echo the query term. A caller matching
  # edges against what it asked for finds nothing and records the gene as an
  # isolate. The fixture pair uses SEPTIN9 because it is that case.
  edges <- string_parse_network(list(list(
    preferredName_A = "SEPT9",
    preferredName_B = "TP53",
    score = 0.9
  )))
  id_map <- string_parse_ids(read_fixture("string_ids.json"))

  reconciled <- string_reconcile_edges(edges, id_map)

  expect_identical(reconciled$gene_a, "SEPTIN9")
  expect_identical(reconciled$gene_b, "TP53")
})

test_that("reconciliation never makes a result worse", {
  edges <- tibble::tibble(gene_a = "A", gene_b = "B", score = 0.9)
  empty_map <- string_parse_ids(list())

  # No map, empty map, and an unmapped endpoint all leave the edges alone.
  expect_identical(string_reconcile_edges(edges, NULL), edges)
  expect_identical(string_reconcile_edges(edges, empty_map), edges)
  expect_identical(
    string_reconcile_edges(
      edges,
      tibble::tibble(
        query = "X",
        preferred = "Y",
        string_id = "1"
      )
    )$gene_a,
    "A"
  )
})

# --- Empty results -----------------------------------------------------------

test_that("no edges is a zero-row tibble, not NULL", {
  # "This set has no high-confidence edges" is a real answer about the set. NULL
  # would make it indistinguishable from a failed call.
  out <- string_parse_network(list())
  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 0L)
})

test_that("no partners parses to NULL", {
  expect_null(string_parse_partners(list()))
})

# --- The client half ---------------------------------------------------------

test_that("STRING's text/json content type is accepted", {
  # STRING serves JSON as text/json, not application/json. A client that trusts
  # the header rejects a valid body. biohttp parses with check_type = FALSE,
  # and this test pins that.
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "string_tp53.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) {
    httr2::response(
      status_code = 200,
      headers = list(`content-type` = "text/json"),
      body = charToRaw(fixture)
    )
  })

  res <- string_partners("TP53")

  expect_true(res$ok)
  expect_identical(biohttp::body_or_null(res)$partner[1], "SFN")
})

test_that("a network reports what was actually queried", {
  # So a caller can tell a gene measured to have no partners from one that was
  # never sent. Reporting the second as the first invents a negative result.
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json("[]"))

  res <- string_network(c("TP53", "NF1"), reconcile = FALSE)
  out <- biohttp::body_or_null(res)

  expect_identical(out$queried, c("TP53", "NF1"))
  expect_identical(out$n_query, 2L)
  expect_false(out$truncated)
  expect_identical(out$n_dropped, 0L)
  expect_identical(nrow(out$edges), 0L)
})

test_that("an oversized set is capped and says so", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json("[]"))
  symbols <- paste0("GENE", seq_len(STRING_MAX_NODES + 25))

  out <- biohttp::body_or_null(string_network(symbols, reconcile = FALSE))

  expect_identical(out$n_query, STRING_MAX_NODES)
  expect_true(out$truncated)
  expect_identical(out$n_dropped, 25L)
})

test_that("the identifier map is read even when there are no edges", {
  # A set with no edges is where an unknown symbol does the most harm: it
  # reads as a gene measured to have no partners.
  reset_transport()
  paths <- character()
  httr2::local_mocked_responses(function(req) {
    paths <<- c(paths, basename(httr2::url_parse(req$url)$path))
    if (grepl("get_string_ids", req$url, fixed = TRUE)) {
      return(mock_json(
        '[{"queryIndex":0,"queryItem":"TP53","preferredName":"TP53"},
          {"queryIndex":1,"queryItem":"NF1","preferredName":"NF1"}]'
      ))
    }
    mock_json("[]")
  })

  res <- string_network(c("TP53", "NF1"), reconcile = TRUE)

  expect_identical(paths, c("network", "get_string_ids"))
  expect_true(res$ok)
  expect_null(res$detail)
})

test_that("reconcile = FALSE sends the network request only", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("[]")
  })

  res <- string_network(c("TP53", "NF1"), reconcile = FALSE)

  expect_identical(calls, 1L)
  expect_null(res$detail)
})

# --- A name STRING matches to a protein with another name --------------------

fixture_text <- function(name) {
  paste(
    readLines(testthat::test_path("fixtures", name), warn = FALSE),
    collapse = ""
  )
}

# A mock STRING that answers every request with one stored response.
string_reply <- function(name) {
  function(req) mock_json(fixture_text(name))
}

test_that("a name STRING does not hold returns the matched protein's partners", {
  # TERC is an RNA gene and has no protein in STRING. STRING matches the name
  # to GAR1 and sends the partners of GAR1.
  reset_transport()
  httr2::local_mocked_responses(string_reply("string_terc.json"))

  res <- string_partners("TERC")
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_identical(nrow(out), 3L)
  expect_true(all(out$matched == "GAR1"))
  expect_match(res$detail, "no protein named TERC", fixed = TRUE)
  expect_match(res$detail, "partners of GAR1", fixed = TRUE)
})

test_that("strict refuses a name STRING matched to another protein", {
  reset_transport()
  httr2::local_mocked_responses(string_reply("string_terc.json"))

  res <- string_partners("TERC", strict = TRUE)

  expect_identical(res$status, "no_data")
  expect_null(biohttp::body_or_null(res))
  expect_match(res$detail, "TERC", fixed = TRUE)
  expect_match(res$detail, 'string_partners("GAR1")', fixed = TRUE)
})

test_that("a newer symbol of the same gene returns its partners with a note", {
  # HGNC names the gene GBA1 and STRING names the protein GBA.
  reset_transport()
  httr2::local_mocked_responses(string_reply("string_gba1.json"))

  res <- string_partners("GBA1")
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_true(all(out$matched == "GBA"))
  expect_match(res$detail, "matched the input to GBA", fixed = TRUE)
})

test_that("a UniProt accession is resolved with no note and never refused", {
  reset_transport()
  httr2::local_mocked_responses(string_reply("string_p04637.json"))

  res <- string_partners("P04637")

  expect_true(res$ok)
  expect_null(res$detail)
  expect_true(all(biohttp::body_or_null(res)$matched == "TP53"))

  reset_transport()
  strict <- string_partners("p04637", strict = TRUE)
  expect_true(strict$ok)
  expect_null(strict$detail)
})

test_that("a STRING id and an Ensembl id are identifiers too", {
  reset_transport()
  httr2::local_mocked_responses(string_reply("string_tp53.json"))

  for (id in c("9606.ENSP00000269305", "ENSP00000269305", "ENSG00000141510")) {
    reset_transport()
    res <- string_partners(id, strict = TRUE)
    expect_true(res$ok)
    expect_null(res$detail)
  }
})

test_that("a name of the form C6orf8 is a name, not a UniProt accession", {
  # C6orf8 has the form of an accession. It is a previous symbol of EGFL8,
  # and STRING matches it to PPT2.
  reset_transport()
  httr2::local_mocked_responses(string_reply("string_c6orf8.json"))

  res <- string_partners("C6orf8")

  expect_true(res$ok)
  expect_true(all(biohttp::body_or_null(res)$matched == "PPT2"))
  expect_match(res$detail, "matched the input to PPT2", fixed = TRUE)

  reset_transport()
  strict <- string_partners("C6orf8", strict = TRUE)
  expect_identical(strict$status, "no_data")
  expect_match(strict$detail, 'string_partners("PPT2")', fixed = TRUE)
})

test_that("only the open reading frame names leave the accession form", {
  expect_identical(
    string_is_identifier(c("C6orf8", "c6ORF8", "C1orf21B", "CXorf21")),
    c(FALSE, FALSE, FALSE, FALSE)
  )
  # B3GAT1 and P2RY12 are gene symbols with the form of an accession.
  expect_identical(
    string_is_identifier(c("P04637", "B3GAT1", "P2RY12", "A0A024R161")),
    c(TRUE, TRUE, TRUE, TRUE)
  )
  expect_false(string_is_identifier("TP53"))
})

test_that("a human symbol asked of mouse returns the mouse protein", {
  # STRING names the mouse protein Trp53.
  reset_transport()
  httr2::local_mocked_responses(string_reply("string_mouse_tp53.json"))

  res <- string_partners("TP53", species = 10090)

  expect_true(res$ok)
  expect_true(all(biohttp::body_or_null(res)$matched == "Trp53"))
  expect_match(res$detail, "Trp53", fixed = TRUE)
})

test_that("a symbol in another case is the same name", {
  reset_transport()
  httr2::local_mocked_responses(string_reply("string_tp53.json"))

  res <- string_partners("tp53", strict = TRUE)

  expect_true(res$ok)
  expect_null(res$detail)
})

test_that("a full table of limit partners carries no note", {
  # The stored response holds five partners.
  reset_transport()
  httr2::local_mocked_responses(string_reply("string_tp53.json"))

  res <- string_partners("TP53", limit = 5)

  expect_identical(nrow(biohttp::body_or_null(res)), 5L)
  expect_null(res$detail)
})

# --- The same for a network --------------------------------------------------

# A mock STRING that answers the network with `network` and the identifier
# map with `ids`, a function of the names asked for. `seen` records the path
# of every request and the names of every identifier-map request.
string_set_mock <- function(network, ids, seen = new.env()) {
  function(req) {
    seen$paths <- c(seen$paths, basename(httr2::url_parse(req$url)$path))
    if (grepl("get_string_ids", req$url, fixed = TRUE)) {
      asked <- httr2::url_parse(req$url)$query$identifiers
      seen$asked <- c(seen$asked, asked)
      return(ids(strsplit(asked, "\r")[[1]]))
    }
    mock_json(network)
  }
}

# Identifier-map rows as STRING writes them, for inline replies.
string_id_rows <- function(query, preferred) {
  rows <- sprintf('{"queryItem":"%s","preferredName":"%s"}', query, preferred)
  mock_json(paste0("[", paste(rows, collapse = ","), "]"))
}

test_that("a plain gene list costs two requests and keeps its edges", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(string_set_mock(
    fixture_text("string_network.json"),
    function(asked) string_id_rows(asked, asked),
    seen
  ))
  genes <- c("TP53", "SUZ12", "NF1", "EGFR", "CDKN2A")

  res <- string_network(genes)
  out <- biohttp::body_or_null(res)

  expect_identical(seen$paths, c("network", "get_string_ids"))
  expect_null(res$detail)
  expect_identical(
    out$edges,
    string_parse_network(read_fixture("string_network.json"))
  )
  expect_identical(out$queried, genes)
})

test_that("edges are renamed to the queried name and detail names the switch", {
  # STRING matches TERC to GAR1. The edges of GAR1 carry the queried name,
  # and `detail` says which protein they belong to.
  reset_transport()
  httr2::local_mocked_responses(string_set_mock(
    fixture_text("string_network_terc.json"),
    function(asked) mock_json(fixture_text("string_ids_terc.json"))
  ))

  res <- string_network(c("TERC", "DKC1", "NOP10", "TERT"))
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_identical(nrow(out$edges), 6L)
  expect_identical(sum(out$edges$gene_a == "TERC"), 3L)
  expect_false("GAR1" %in% c(out$edges$gene_a, out$edges$gene_b))
  expect_identical(out$queried, c("TERC", "DKC1", "NOP10", "TERT"))
  expect_match(res$detail, "TERC (GAR1)", fixed = TRUE)
  expect_false(grepl("DKC1", res$detail, fixed = TRUE))
})

test_that("a STRING name that was queried is not renamed to another input", {
  # Queried as GAR1, TERC, DKC1, the map has TERC -> GAR1 and no row for
  # GAR1, because it holds one row per protein. The edges of GAR1 stay GAR1.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(string_set_mock(
    '[{"preferredName_A":"GAR1","preferredName_B":"DKC1","score":0.999}]',
    function(asked) string_id_rows(c("TERC", "DKC1"), c("GAR1", "DKC1")),
    seen
  ))

  res <- string_network(c("GAR1", "TERC", "DKC1"))
  edges <- biohttp::body_or_null(res)$edges

  expect_identical(seen$paths, c("network", "get_string_ids"))
  expect_identical(edges$gene_a, "GAR1")
  expect_identical(edges$gene_b, "DKC1")
  expect_match(res$detail, "TERC (GAR1)", fixed = TRUE)
  expect_false(grepl("No match", res$detail, fixed = TRUE))
})

test_that("accessions are renamed to the accessions with no note", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(string_set_mock(
    fixture_text("string_network_accessions.json"),
    function(asked) mock_json(fixture_text("string_ids_accessions.json")),
    seen
  ))
  accessions <- c("P04637", "Q00987", "Q13315")

  for (strict in c(FALSE, TRUE)) {
    reset_transport()
    res <- string_network(accessions, strict = strict)
    out <- biohttp::body_or_null(res)

    expect_true(res$ok)
    expect_null(res$detail)
    expect_identical(nrow(out$edges), 3L)
    expect_setequal(c(out$edges$gene_a, out$edges$gene_b), accessions)
    expect_identical(out$queried, accessions)
  }
})

test_that("strict leaves out an input matched to another protein", {
  # GAR1 was not queried, so its three edges go, and TERC is not in
  # `queried`.
  reset_transport()
  httr2::local_mocked_responses(string_set_mock(
    fixture_text("string_network_terc.json"),
    function(asked) mock_json(fixture_text("string_ids_terc.json"))
  ))

  res <- string_network(c("TERC", "DKC1", "NOP10", "TERT"), strict = TRUE)
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_identical(nrow(out$edges), 3L)
  expect_setequal(
    c(out$edges$gene_a, out$edges$gene_b),
    c("DKC1", "NOP10", "TERT")
  )
  expect_identical(out$queried, c("DKC1", "NOP10", "TERT"))
  expect_identical(out$n_query, 3L)
  expect_match(res$detail, "Left out", fixed = TRUE)
  expect_match(res$detail, "TERC (GAR1)", fixed = TRUE)
})

test_that("strict keeps the edges of a protein that was itself queried", {
  reset_transport()
  httr2::local_mocked_responses(string_set_mock(
    '[{"preferredName_A":"GAR1","preferredName_B":"DKC1","score":0.999}]',
    function(asked) string_id_rows(c("TERC", "DKC1"), c("GAR1", "DKC1"))
  ))

  res <- string_network(c("GAR1", "TERC", "DKC1"), strict = TRUE)
  out <- biohttp::body_or_null(res)

  expect_identical(out$edges$gene_a, "GAR1")
  expect_identical(out$queried, c("GAR1", "DKC1"))
  expect_match(res$detail, "TERC (GAR1)", fixed = TRUE)
})

test_that("strict reads the identifier map without reconcile", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(string_set_mock(
    fixture_text("string_network_terc.json"),
    function(asked) mock_json(fixture_text("string_ids_terc.json")),
    seen
  ))

  res <- string_network(
    c("TERC", "DKC1", "NOP10", "TERT"),
    reconcile = FALSE,
    strict = TRUE
  )

  expect_identical(seen$paths, c("network", "get_string_ids"))
  expect_identical(nrow(biohttp::body_or_null(res)$edges), 3L)
})

test_that("a symbol STRING does not know is named in detail", {
  # STRING leaves an unknown name out of the map and answers 404 when asked
  # for it alone.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(string_set_mock(
    "[]",
    function(asked) {
      if (identical(asked, "NOTAGENE1")) {
        return(mock_json('{"Error":"not found"}', status = 404L))
      }
      string_id_rows("TP53", "TP53")
    },
    seen
  ))

  res <- string_network(c("TP53", "NOTAGENE1"))
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_identical(nrow(out$edges), 0L)
  expect_identical(out$queried, c("TP53", "NOTAGENE1"))
  expect_identical(res$detail, "No match in STRING: NOTAGENE1.")
  expect_identical(seen$asked, c("TP53\rNOTAGENE1", "NOTAGENE1"))
})

test_that("a name left out of the map for sharing a protein is asked again", {
  # The map holds one row per protein. DEC1 and BHLHE40 match the same
  # protein, so the first reply has no row for DEC1.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(string_set_mock(
    '[{"preferredName_A":"BHLHE40","preferredName_B":"CLOCK","score":0.994}]',
    function(asked) {
      if (identical(asked, "DEC1")) {
        return(string_id_rows("DEC1", "BHLHE40"))
      }
      string_id_rows(c("CLOCK", "BHLHE40"), c("CLOCK", "BHLHE40"))
    },
    seen
  ))

  res <- string_network(c("DEC1", "CLOCK", "BHLHE40"))
  edges <- biohttp::body_or_null(res)$edges

  expect_length(seen$asked, 2L)
  expect_identical(edges$gene_a, "BHLHE40")
  expect_match(res$detail, "DEC1 (BHLHE40)", fixed = TRUE)
  expect_false(grepl("No match", res$detail, fixed = TRUE))
})

test_that("a network names a C6orf8 input as matched to another protein", {
  reset_transport()
  httr2::local_mocked_responses(string_set_mock(
    '[{"preferredName_A":"PPT2","preferredName_B":"AGER","score":0.9}]',
    function(asked) string_id_rows(c("C6ORF8", "AGER"), c("PPT2", "AGER"))
  ))

  res <- string_network(c("C6orf8", "AGER"))
  expect_match(res$detail, "C6ORF8 (PPT2)", fixed = TRUE)

  reset_transport()
  strict <- string_network(c("C6orf8", "AGER"), strict = TRUE)
  expect_identical(nrow(biohttp::body_or_null(strict)$edges), 0L)
  expect_identical(biohttp::body_or_null(strict)$queried, "AGER")
})

test_that("rows read before a failed map request are used", {
  # The first reply maps SEPTIN9 to SEPT9 and has no row for NOTAGENE1. The
  # request that asks for NOTAGENE1 again fails.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(string_set_mock(
    '[{"preferredName_A":"SEPT9","preferredName_B":"TP53","score":0.9}]',
    function(asked) {
      if (identical(asked, "NOTAGENE1")) {
        return(mock_json("{}", status = 500L))
      }
      mock_json(fixture_text("string_ids.json"))
    },
    seen
  ))

  res <- string_network(c("SEPTIN9", "TP53", "NOTAGENE1"), max_tries = 1)
  edges <- biohttp::body_or_null(res)$edges

  expect_true(res$ok)
  expect_length(seen$asked, 2L)
  expect_identical(edges$gene_a, "SEPTIN9")
  expect_identical(edges$gene_b, "TP53")
  expect_match(res$detail, "SEPTIN9 (SEPT9)", fixed = TRUE)
  expect_match(res$detail, "identifier map failed", fixed = TRUE)
  expect_match(res$detail, "could not be checked", fixed = TRUE)
  expect_match(res$detail, "NOTAGENE1", fixed = TRUE)
  expect_false(grepl("No match", res$detail, fixed = TRUE))
})

test_that("strict fails when a later map request fails", {
  reset_transport()
  httr2::local_mocked_responses(string_set_mock(
    '[{"preferredName_A":"SEPT9","preferredName_B":"TP53","score":0.9}]',
    function(asked) {
      if (identical(asked, "NOTAGENE1")) {
        return(mock_json("{}", status = 500L))
      }
      mock_json(fixture_text("string_ids.json"))
    }
  ))

  res <- string_network(
    c("SEPTIN9", "TP53", "NOTAGENE1"),
    strict = TRUE,
    max_tries = 1
  )

  expect_false(res$ok)
  expect_identical(res$http, 500L)
})

test_that("the identifier map is asked three times at most", {
  # Five names of one protein. Each reply has a row for the last of them
  # only, so the map would take five requests to name them all.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(string_set_mock(
    "[]",
    function(asked) {
      names <- setdiff(asked, "TP53")
      query <- c(intersect(asked, "TP53"), names[length(names)])
      string_id_rows(query, ifelse(query == "TP53", "TP53", "KMT2A"))
    },
    seen
  ))
  inputs <- c("TP53", paste0("NAME", 1:5))

  res <- string_network(inputs)

  expect_true(res$ok)
  expect_identical(seen$paths, c("network", rep("get_string_ids", 3)))
  expect_match(
    res$detail,
    "NAME5 (KMT2A), NAME4 (KMT2A), NAME3 (KMT2A)",
    fixed = TRUE
  )
  expect_match(res$detail, "out of 3 replies", fixed = TRUE)
  expect_match(res$detail, "names: NAME1, NAME2.", fixed = TRUE)
  expect_false(grepl("No match", res$detail, fixed = TRUE))
})

test_that("detail lists ten names and counts the others", {
  reset_transport()
  httr2::local_mocked_responses(string_set_mock(
    "[]",
    function(asked) {
      if (!("TP53" %in% asked)) {
        return(mock_json('{"Error":"not found"}', status = 404L))
      }
      string_id_rows("TP53", "TP53")
    }
  ))

  res <- string_network(c("TP53", paste0("NOTAGENE", 1:12)))

  expect_identical(
    res$detail,
    paste0(
      "No match in STRING: ",
      paste0("NOTAGENE", 1:10, collapse = ", "),
      " and 2 more."
    )
  )
  expect_identical(string_name_list(c("A", "B")), "A, B")
})

test_that("a failed identifier map keeps the edges and says so", {
  reset_transport()
  httr2::local_mocked_responses(string_set_mock(
    fixture_text("string_network_terc.json"),
    function(asked) mock_json("{}", status = 500L)
  ))

  res <- string_network(c("TERC", "DKC1", "NOP10", "TERT"), max_tries = 1)
  edges <- biohttp::body_or_null(res)$edges

  expect_true(res$ok)
  expect_identical(nrow(edges), 6L)
  expect_true("GAR1" %in% edges$gene_a)
  expect_match(res$detail, "identifier map", fixed = TRUE)
})

test_that("strict fails when the identifier map cannot be read", {
  # Without the map there is no telling which edges belong to another
  # protein.
  reset_transport()
  httr2::local_mocked_responses(string_set_mock(
    fixture_text("string_network_terc.json"),
    function(asked) mock_json("{}", status = 500L)
  ))

  res <- string_network(
    c("TERC", "DKC1", "NOP10", "TERT"),
    strict = TRUE,
    max_tries = 1
  )

  expect_false(res$ok)
  expect_identical(res$http, 500L)
})

test_that("fewer than two genes is no_data and never reaches the network", {
  reset_transport()
  expect_identical(string_network("TP53")$status, "no_data")
  expect_identical(string_network(character())$status, "no_data")
})

test_that("a blank symbol is no_data for partners too", {
  reset_transport()
  expect_identical(string_partners("")$status, "no_data")
})
