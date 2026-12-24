# --- Recorded fixture --------------------------------------------------------

test_that("the recorded MyGene fixture parses to the expected gene", {
  body <- read_fixture("mygene_tp53.json")
  out <- mygene_parse_hits(body, "TP53")

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 1L)
  expect_identical(out$symbol, "TP53")
  expect_identical(out$entrez, "7157")
  expect_identical(out$ensembl_gene, "ENSG00000141510")
  expect_identical(out$uniprot, "P04637")
  expect_identical(out$name, "tumor protein p53")
  expect_identical(out$type_of_gene, "protein-coding")
  expect_match(out$summary, "tumor suppressor")
})

test_that("uniprot takes Swiss-Prot, not the first TrEMBL accession", {
  # The fixture carries a Swiss-Prot scalar and a long TrEMBL array. Reading the
  # wrong one yields a plausible accession for the wrong protein record.
  body <- read_fixture("mygene_tp53.json")
  expect_identical(mygene_parse_hits(body, "TP53")$uniprot, "P04637")
})

# --- The scoring trap --------------------------------------------------------

test_that("an exact symbol match beats a higher-scored match to another gene", {
  # Querying TTN with the alias and retired scopes returns TTR (entrez 7276)
  # ahead of TTN (7273). Taking the top hit returns the wrong gene, and
  # nothing about the row looks wrong.
  hits <- list(
    list(symbol = "TTR", entrezgene = "7276", `_score` = 19.07),
    list(symbol = "TTN", entrezgene = "7273", `_score` = 18.29)
  )
  expect_identical(mygene_pick_hit(hits, "TTN")$entrezgene, "7273")
})

test_that("a deliberate alias still falls back to the best-scored hit", {
  # "p53" is nobody's official symbol, so there is no exact match to prefer and
  # MyGene's own ranking is the right answer.
  hits <- list(
    list(symbol = "TP53", entrezgene = "7157"),
    list(symbol = "TP53BP1", entrezgene = "7158")
  )
  expect_identical(mygene_pick_hit(hits, "p53")$entrezgene, "7157")
})

test_that("picking from no hits is NULL instead of an error", {
  expect_null(mygene_pick_hit(list(), "TP53"))
  expect_null(mygene_pick_hit(NULL, "TP53"))
})

# --- An alias several genes share --------------------------------------------

# The hits of one query in the recorded batch reply. The request was the
# client's own POST for GBA, p53, PD1, insulin, p16, GNAS and TTN.
mygene_alias_hits <- function(query) {
  body <- read_fixture("mygene_batch_aliases.json")
  Filter(function(hit) identical(hit$query, query), body)
}

test_that("an alias three genes share with one score picks no gene", {
  # PD1 is an alias of SPATA2, SNCA and PDCD1. MyGene scores the three the
  # same and lists them in an order that changes between requests, so the
  # first one is a gene chosen by chance.
  hits <- mygene_alias_hits("PD1")
  expect_length(hits, 3)
  expect_length(unique(vapply(hits, function(hit) hit$`_score`, 0)), 1)

  expect_null(mygene_pick_hit(hits, "PD1"))
  expect_identical(
    mygene_tied_symbols(hits, "PD1"),
    c("PDCD1", "SNCA", "SPATA2")
  )
})

test_that("one hit that outscores the rest resolves an alias", {
  # p16 finds CDKN2A at about 21.8 and H3P10 at about 7.
  hits <- mygene_alias_hits("p16")
  expect_length(hits, 2)

  expect_identical(mygene_pick_hit(hits, "p16")$symbol, "CDKN2A")
  expect_identical(mygene_tied_symbols(hits, "p16"), character())
})

test_that("an alias with one hit resolves", {
  hits <- mygene_alias_hits("GBA")
  expect_length(hits, 1)
  expect_identical(mygene_pick_hit(hits, "GBA")$symbol, "GBA1")
})

test_that("an official symbol wins even when hits tie on score", {
  hits <- list(
    list(symbol = "AAA", entrezgene = "1", `_score` = 20),
    list(symbol = "PD1", entrezgene = "2", `_score` = 20)
  )
  expect_identical(mygene_pick_hit(hits, "pd1")$entrezgene, "2")
  expect_identical(mygene_tied_symbols(hits, "pd1"), character())
})

test_that("scores that differ only in the last digits count as tied", {
  # The same alias match scored 21.539219 in one reply and 21.539892 in
  # another, so two tied hits can differ by a rounding step.
  hits <- list(
    list(symbol = "SNCA", `_score` = 21.539892),
    list(symbol = "PDCD1", `_score` = 21.539219),
    list(symbol = "OTHER", `_score` = 7.04)
  )
  expect_null(mygene_pick_hit(hits, "PD1"))
  expect_identical(mygene_tied_symbols(hits, "PD1"), c("PDCD1", "SNCA"))
})

test_that("the batch parser gives a shared alias a row of NA", {
  body <- read_fixture("mygene_batch_aliases.json")
  out <- mygene_parse_batch(body, c("GBA", "PD1", "p53", "insulin"))

  expect_identical(out$symbol, c("GBA1", "PD1", "TP53", "insulin"))
  expect_identical(out$entrez, c("2629", NA, "7157", NA))
})

test_that("the single parser gives a shared alias NULL", {
  body <- list(hits = mygene_alias_hits("PD1"))
  expect_null(mygene_parse_hits(body, "PD1"))
})

test_that("hits parsed with no queried symbol follow the same rule", {
  # With no symbol to match, the score alone decides.
  expect_null(mygene_parse_hits(list(hits = mygene_alias_hits("PD1"))))
  expect_identical(
    mygene_parse_hits(list(hits = mygene_alias_hits("p16")))$symbol,
    "CDKN2A"
  )
})

# --- Several Swiss-Prot accessions -------------------------------------------

test_that("n_uniprot counts the Swiss-Prot accessions of a gene", {
  # GNAS has four reviewed entries, one per product of the locus. `uniprot`
  # is the first MyGene lists, and the count shows there are others.
  body <- read_fixture("mygene_batch_aliases.json")
  out <- mygene_parse_batch(body, c("GNAS", "p53", "insulin"))

  expect_identical(out$n_uniprot, c(4L, 1L, NA_integer_))
  expect_identical(
    out$uniprot[1],
    mygene_alias_hits("GNAS")[[1]]$uniprot$`Swiss-Prot`[[1]]
  )
  expect_identical(out$uniprot[2], "P04637")
})

test_that("a gene with no Swiss-Prot accession has n_uniprot 0", {
  body <- list(hits = list(list(symbol = "H3P10", entrezgene = "115482713")))
  out <- mygene_parse_hits(body, "H3P10")

  expect_identical(out$n_uniprot, 0L)
  expect_true(is.na(out$uniprot))
})

# --- The batch parser --------------------------------------------------------

test_that("batch results come back in input order, one row per input", {
  # MyGene returns the flat array in whatever order it likes, so a caller that
  # zips by position needs this guarantee. A dropped row would shift every row
  # after it onto the wrong gene.
  body <- list(
    list(query = "EGFR", symbol = "EGFR", entrezgene = "1956"),
    list(query = "TP53", symbol = "TP53", entrezgene = "7157")
  )
  out <- mygene_parse_batch(body, c("TP53", "EGFR"))

  expect_identical(nrow(out), 2L)
  expect_identical(out$symbol, c("TP53", "EGFR"))
  expect_identical(out$entrez, c("7157", "1956"))
})

test_that("an unmatched token becomes an NA row, not a missing row", {
  body <- list(
    list(query = "TP53", symbol = "TP53", entrezgene = "7157"),
    list(query = "NOPE", notfound = TRUE)
  )
  out <- mygene_parse_batch(body, c("TP53", "NOPE"))

  expect_identical(nrow(out), 2L)
  expect_identical(out$symbol, c("TP53", "NOPE"))
  expect_true(is.na(out$entrez[2]))
})

test_that("an unusable token still occupies its row", {
  out <- mygene_parse_batch(list(), c("TP53", "   "))
  expect_identical(nrow(out), 2L)
  expect_true(is.na(out$entrez[1]))
})

test_that("the batch parser applies the exact-symbol rule too", {
  body <- list(
    list(query = "TTN", symbol = "TTR", entrezgene = "7276"),
    list(query = "TTN", symbol = "TTN", entrezgene = "7273")
  )
  expect_identical(mygene_parse_batch(body, "TTN")$entrez, "7273")
})

# --- The client half ---------------------------------------------------------

# A mock of MyGene's batch POST. It answers with the recorded hits of the
# queries it was sent, and with `notfound` for any other, the way MyGene does.
# `seen` collects each request.
mygene_alias_mock <- function(seen = new.env()) {
  body <- read_fixture("mygene_batch_aliases.json")
  function(req) {
    seen$requests <- c(seen$requests, list(req))
    queries <- unlist(req$body$data$q, use.names = FALSE)
    hits <- unlist(
      lapply(queries, function(query) {
        found <- Filter(function(hit) identical(hit$query, query), body)
        if (length(found) > 0) {
          found
        } else {
          list(list(query = query, notfound = TRUE))
        }
      }),
      recursive = FALSE
    )
    mock_json(jsonlite::toJSON(hits, auto_unbox = TRUE))
  }
}

test_that("mygene_gene returns an ok envelope carrying the table", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  httr2::local_mocked_responses(mygene_alias_mock())

  res <- mygene_gene("TTN")

  expect_true(res$ok)
  expect_identical(res$status, "ok")
  expect_identical(res$source, "MyGene")
  expect_identical(biohttp::body_or_null(res)$symbol, "TTN")
  expect_identical(biohttp::body_or_null(res)$entrez, "7273")
})

test_that("a symbol is sent as a batch POST with the batch scopes", {
  # A GET with the symbol as `q` searches every field of every gene. Its first
  # hit for GBA is LOC106627981, and for p53 it is PURPL.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mygene_alias_mock(seen))

  mygene_gene("GBA")

  expect_length(seen$requests, 1)
  req <- seen$requests[[1]]
  expect_identical(req$url, "https://mygene.info/v3/query")
  expect_identical(unlist(req$body$data$q), "GBA")
  expect_identical(req$body$data$scopes, MYGENE_BATCH_SCOPES)
  expect_identical(req$body$data$species, "human")
})

test_that("an alias or a previous symbol gives the gene the batch gives", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  httr2::local_mocked_responses(mygene_alias_mock())
  aliases <- c("GBA", "p53", "p16")

  single <- vapply(
    aliases,
    function(alias) biohttp::body_or_null(mygene_gene(alias))$symbol,
    character(1),
    USE.NAMES = FALSE
  )
  batch <- biohttp::body_or_null(mygene_genes(aliases))

  expect_identical(single, c("GBA1", "TP53", "CDKN2A"))
  expect_identical(batch$symbol, single)
})

test_that("a word that is no symbol or alias is no_data", {
  # No gene has insulin as a symbol or an alias. It fits no accession
  # pattern either, so one request is made.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mygene_alias_mock(seen))

  res <- mygene_gene("insulin")

  expect_identical(res$status, "no_data")
  expect_null(biohttp::body_or_null(res))
  expect_length(seen$requests, 1)
})

test_that("an alias several genes share is no_data and names the genes", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  httr2::local_mocked_responses(mygene_alias_mock())

  res <- mygene_gene("PD1")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "PD1 (PDCD1, SNCA, SPATA2)", fixed = TRUE)
})

test_that("the batch marks a shared alias no_data and names the genes", {
  # A shared alias is no_data and has its candidates in their own column. A
  # gene MyGene does not know is ok and has none.
  skip_if_not_installed("jsonlite")
  reset_transport()
  httr2::local_mocked_responses(mygene_alias_mock())

  res <- mygene_genes(c("TTN", "PD1", "insulin", "PD1"))

  expect_identical(res$status, "ok")
  out <- biohttp::body_or_null(res)
  expect_identical(out$symbol, c("TTN", "PD1", "insulin", "PD1"))
  expect_identical(out$entrez, c("7273", NA, NA, NA))
  expect_identical(out$status, c("ok", "no_data", "ok", "no_data"))
  expect_identical(
    out$candidate_symbols,
    c(NA, "PDCD1; SNCA; SPATA2", NA, "PDCD1; SNCA; SPATA2")
  )
  expect_identical(
    utils::tail(names(out), 2L),
    c("candidate_symbols", "status")
  )
  expect_match(res$detail, "PD1 (PDCD1, SNCA, SPATA2)", fixed = TRUE)
})

test_that("a batch with no shared alias has no detail", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  httr2::local_mocked_responses(mygene_alias_mock())

  res <- mygene_genes(c("TTN", "GBA"))

  expect_null(res$detail)
  out <- biohttp::body_or_null(res)
  expect_identical(out$status, c("ok", "ok"))
  expect_identical(out$candidate_symbols, c(NA_character_, NA_character_))
  expect_identical(
    utils::tail(names(out), 2L),
    c("candidate_symbols", "status")
  )
})

test_that("an Entrez id is looked up on its own field with a GET", {
  reset_transport()
  req_seen <- NULL
  httr2::local_mocked_responses(function(req) {
    req_seen <<- req
    mock_json('{"hits":[{"symbol":"TP53","entrezgene":"7157","_score":26.2}]}')
  })

  res <- mygene_gene("7157")

  expect_identical(res$status, "ok")
  expect_identical(biohttp::body_or_null(res)$symbol, "TP53")
  expect_match(req_seen$url, "q=entrezgene%3A7157&", fixed = TRUE)
  expect_null(req_seen$body)
})

test_that("an id lookup keeps the first hit when hits share a score", {
  # The tie rule is for an alias. An id names its gene, and MyGene's first hit
  # is the answer.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"hits":[{"symbol":"AAA","entrezgene":"1","_score":20},',
      '{"symbol":"BBB","entrezgene":"2","_score":20}]}'
    ))
  })

  res <- mygene_gene("12345")

  expect_identical(res$status, "ok")
  expect_identical(biohttp::body_or_null(res)$symbol, "AAA")
})

# --- Accessions and transcript ids -------------------------------------------

# A mock of both MyGene routes. The batch POST answers `notfound`, or with
# `post_hit` when one is given. The GET answers with `get_body`. `seen`
# collects the requests.
mygene_accession_mock <- function(seen, get_body, post_hit = NULL) {
  function(req) {
    seen$requests <- c(seen$requests, list(req))
    if (is.null(req$body)) {
      return(mock_json(get_body))
    }
    query <- unlist(req$body$data$q, use.names = FALSE)
    mock_json(
      post_hit %||% paste0('[{"query":"', query, '","notfound":true}]')
    )
  }
}

test_that("a UniProt accession is looked up on the uniprot field", {
  # The batch scopes hold no protein or transcript id, so the POST answers
  # notfound for P04637. A GET for uniprot:P04637 finds TP53.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mygene_accession_mock(
    seen,
    read_fixture_text("mygene_tp53.json")
  ))

  res <- mygene_gene("P04637")

  expect_identical(res$status, "ok")
  expect_identical(biohttp::body_or_null(res)$symbol, "TP53")
  expect_identical(biohttp::body_or_null(res)$entrez, "7157")
  expect_length(seen$requests, 2)
  expect_identical(unlist(seen$requests[[1]]$body$data$q), "P04637")
  expect_match(seen$requests[[2]]$url, "q=uniprot%3AP04637&", fixed = TRUE)
  expect_match(seen$requests[[2]]$url, "species=human", fixed = TRUE)
})

test_that("RefSeq and Ensembl transcript and protein ids have their fields", {
  # MyGene's `refseq` field finds a RefSeq id without its version, and with
  # the current version only: NM_000546 and NM_000546.6 find TP53, and
  # NM_000546.5 finds nothing. So the version is dropped. MyGene indexes an
  # Ensembl transcript or protein id without one, so that version is dropped.
  terms <- c(
    "NM_000546" = "refseq:NM_000546",
    "NM_000546.6" = "refseq:NM_000546",
    "NM_000546.5" = "refseq:NM_000546",
    "NP_000537.2" = "refseq:NP_000537",
    "XP_047285112.1" = "refseq:XP_047285112",
    "XM_047429156" = "refseq:XM_047429156",
    "NR_176326" = "refseq:NR_176326",
    "ENST00000269305" = "ensembl.transcript:ENST00000269305",
    "ENST00000269305.9" = "ensembl.transcript:ENST00000269305",
    "ENSP00000269305.4" = "ensembl.protein:ENSP00000269305",
    "A0A024R1R8" = "uniprot:A0A024R1R8"
  )
  for (id in names(terms)) {
    expect_identical(mygene_accession_term(id), terms[[id]])
  }
  expect_null(mygene_accession_term("insulin"))
  expect_null(mygene_accession_term("TP53"))
  expect_null(mygene_accession_term("HLA-A"))
})

test_that("a RefSeq id with an older version resolves", {
  # NM_000546.5 is a version of the TP53 transcript that RefSeq has replaced.
  # Variant files and HGVS names keep such versions for years.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mygene_accession_mock(
    seen,
    read_fixture_text("mygene_tp53.json")
  ))

  res <- mygene_gene("NM_000546.5")

  expect_identical(res$status, "ok")
  expect_identical(biohttp::body_or_null(res)$symbol, "TP53")
  expect_length(seen$requests, 2)
  expect_match(seen$requests[[2]]$url, "q=refseq%3ANM_000546&", fixed = TRUE)
})

test_that("a versioned transcript id resolves without its version", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mygene_accession_mock(
    seen,
    read_fixture_text("mygene_tp53.json")
  ))

  res <- mygene_gene("ENST00000269305.9")

  expect_identical(biohttp::body_or_null(res)$symbol, "TP53")
  expect_match(
    seen$requests[[2]]$url,
    "q=ensembl.transcript%3AENST00000269305&",
    fixed = TRUE
  )
})

test_that("a symbol shaped like an accession resolves as a symbol", {
  # P2RY12 fits the UniProt pattern and is the symbol of a gene. The symbol
  # lookup answers, and no second request is made.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mygene_accession_mock(
    seen,
    '{"hits":[]}',
    post_hit = paste0(
      '[{"query":"P2RY12","_id":"64805","_score":148.79999,',
      '"symbol":"P2RY12","entrezgene":"64805"}]'
    )
  ))

  res <- mygene_gene("P2RY12")

  expect_identical(biohttp::body_or_null(res)$entrez, "64805")
  expect_length(seen$requests, 1)
})

test_that("an accession MyGene does not know is no_data", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mygene_accession_mock(seen, '{"hits":[]}'))

  res <- mygene_gene("P00000")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "P00000", fixed = TRUE)
  expect_length(seen$requests, 2)
})

test_that("an accession lookup keeps the first of several genes", {
  # P62805 is histone H4, which fourteen genes encode with one score.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mygene_accession_mock(
    seen,
    paste0(
      '{"hits":[{"_id":"8294","_score":15.1942835,"symbol":"H4C9"},',
      '{"_id":"8367","_score":15.1942835,"symbol":"H4C5"}]}'
    )
  ))

  res <- mygene_gene("P62805")

  expect_identical(res$status, "ok")
  expect_identical(biohttp::body_or_null(res)$symbol, "H4C9")
})

test_that("a failed accession lookup passes its envelope on", {
  reset_transport()
  withr::defer(reset_transport())
  httr2::local_mocked_responses(function(req) {
    if (is.null(req$body)) {
      return(httr2::response(status_code = 503))
    }
    mock_json('[{"query":"P04637","notfound":true}]')
  })

  res <- mygene_gene("P04637", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
})

# --- The species -------------------------------------------------------------

test_that("a taxonomy id given as a number is sent as text", {
  # MyGene answers the POST with HTTP 400 when `species` is a JSON number. It
  # takes a taxonomy id as a string only.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mygene_alias_mock(seen))

  single <- mygene_gene("TTN", species = 9606)
  batch <- mygene_genes(c("TTN", "GBA"), species = 9606)

  expect_identical(single$status, "ok")
  expect_identical(batch$status, "ok")
  expect_length(seen$requests, 2)
  expect_identical(seen$requests[[1]]$body$data$species, "9606")
  expect_identical(seen$requests[[2]]$body$data$species, "9606")
})

test_that("a large taxonomy id is not written with an exponent", {
  expect_identical(mygene_batch_body("TP53", 100000)$species, "100000")
  expect_identical(mygene_batch_body("TP53", "human")$species, "human")
})

# --- A body that is no list of hits ------------------------------------------

test_that("a 200 reply that does not echo the query is an error", {
  # The batch POST answers each query with a hit or with `notfound`. An object
  # in place of that array says nothing about the gene.
  reset_transport()
  withr::defer(reset_transport())
  httr2::local_mocked_responses(function(req) {
    mock_json('{"success":false,"error":"something went wrong"}')
  })

  res <- mygene_gene("TP53")

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_match(res$detail, "unexpected body", fixed = TRUE)
})

test_that("an empty array from the POST is an error too", {
  reset_transport()
  withr::defer(reset_transport())
  httr2::local_mocked_responses(function(req) mock_json("[]"))

  res <- mygene_gene("TP53")

  expect_identical(res$status, "error")
  expect_match(res$detail, "unexpected body", fixed = TRUE)
})

test_that("a blank identifier is no_data and never reaches the network", {
  reset_transport()
  # No mock installed, so a dispatched request would attempt a real call.
  res <- mygene_gene("   ")
  expect_identical(res$status, "no_data")
})

test_that("a symbol MyGene does not know is no_data instead of a wrong gene", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('[{"query":"NOSUCHGENE","notfound":true}]')
  })
  expect_identical(mygene_gene("NOSUCHGENE")$status, "no_data")
})

test_that("an id with an empty hit list is no_data", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json('{"hits":[]}'))
  expect_identical(mygene_gene("999999999")$status, "no_data")
})

test_that("a transport failure passes the envelope straight through", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 503)
  })
  res <- mygene_gene("TP53")

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$source, "MyGene")
  reset_transport()
})

# --- The HGNC id -------------------------------------------------------------

test_that("HGNC is requested, and it is upper case", {
  # Every other field is lower case. MyGene names this one HGNC in both the
  # request and the response, so asking for `hgnc` returns nothing and reads as
  # "this gene has no HGNC id".
  reset_transport()
  url <- NULL
  fields <- NULL
  httr2::local_mocked_responses(function(req) {
    if (is.null(req$body)) {
      url <<- req$url
      return(mock_json('{"hits":[]}'))
    }
    fields <<- req$body$data$fields
    mock_json('[{"query":"TP53","notfound":true}]')
  })

  # A symbol goes out as a POST and an id as a GET. Both ask for the field.
  mygene_gene("TP53")
  mygene_gene("7157")

  expect_true("HGNC" %in% strsplit(fields, ",", fixed = TRUE)[[1]])
  expect_false("hgnc" %in% strsplit(fields, ",", fixed = TRUE)[[1]])
  expect_match(url, "HGNC", fixed = TRUE)
  expect_false(grepl("fields=[^&]*[^A-Z]hgnc", url))
})

test_that("the HGNC id is read off a hit", {
  # The stored response has no HGNC field, so this is pinned against a record
  # and not against the fixture.
  body <- list(hits = list(list(symbol = "TP53", HGNC = "11998")))
  out <- mygene_parse_hits(body, "TP53")

  expect_identical(out$hgnc, "11998")
})

test_that("the id stays in the bare form MyGene sends", {
  # Monarch wants HGNC:11998 and builds that itself. Baking one consumer's
  # formatting into the column would make every other consumer strip it again.
  body <- list(hits = list(list(symbol = "TP53", HGNC = "11998")))

  expect_false(grepl(
    "HGNC:",
    mygene_parse_hits(body, "TP53")$hgnc,
    fixed = TRUE
  ))
})

test_that("a gene with no HGNC id gets NA, not an error", {
  body <- list(hits = list(list(symbol = "TP53")))
  expect_true(is.na(mygene_parse_hits(body, "TP53")$hgnc))
})

test_that("the batch path carries the column too", {
  body <- list(
    list(query = "TP53", symbol = "TP53", HGNC = "11998"),
    list(query = "NOPE", notfound = TRUE)
  )
  out <- mygene_parse_batch(body, c("TP53", "NOPE"))

  expect_identical(out$hgnc, c("11998", NA_character_))
})

# --- Genes with several Ensembl ids -----------------------------------------

test_that("PTEN keeps its reference id when MyGene also lists a patch id", {
  # A reply to the client's own request: q=PTEN, species=human, size=5 and
  # MYGENE_FIELDS. MyGene sends `ensembl` as a list of two objects, and the
  # second id sits on HG2334_PATCH. Reading `ensembl.gene` off that list
  # gives NA.
  body <- read_fixture("mygene_pten.json")
  expect_null(names(body$hits[[1]]$ensembl))

  out <- mygene_parse_hits(body, "PTEN")
  expect_identical(out$ensembl_gene, "ENSG00000171862")
})

test_that("HLA-A keeps the chromosome 6 id, which MyGene lists last", {
  # A reply to the same request as above with q=HLA-A. HLA-A has eight ids
  # here, seven of them on alternate haplotypes. The first in the list is
  # one of those, so taking the first would give an id that looks fine and that
  # Open Targets and the Human Protein Atlas do not know.
  body <- read_fixture("mygene_hla_a.json")
  ensembl <- body$hits[[1]]$ensembl
  expect_length(ensembl, 8)
  expect_false(identical(ensembl[[1]]$gene, "ENSG00000206503"))

  out <- mygene_parse_hits(body, "HLA-A")
  expect_identical(out$ensembl_gene, "ENSG00000206503")
})

test_that("a gene with an id on X and one on Y keeps the X one", {
  # SHOX sits in the region X and Y share, with a separate id on each. Y is
  # listed first here, so the test shows the pick follows the chromosome and
  # not the list order.
  body <- list(
    hits = list(list(
      symbol = "SHOX",
      ensembl = list(
        list(gene = "ENSG00000292354"),
        list(gene = "ENSG00000185960")
      ),
      genomic_pos = list(
        list(chr = "Y", ensemblgene = "ENSG00000292354"),
        list(chr = "X", ensemblgene = "ENSG00000185960")
      )
    ))
  )

  expect_identical(
    mygene_parse_hits(body, "SHOX")$ensembl_gene,
    "ENSG00000185960"
  )
})

test_that("several ids and none on a reference chromosome give NA", {
  # HLA-DRB3 exists only on alternate haplotypes. Any of its three ids would
  # be a guess, and none of them is a reference id.
  body <- list(
    hits = list(list(
      symbol = "HLA-DRB3",
      ensembl = list(
        list(gene = "ENSG00000231679"),
        list(gene = "ENSG00000230463"),
        list(gene = "ENSG00000196101")
      ),
      genomic_pos = list(
        list(chr = "HSCHR6_MHC_QBL_CTG1", ensemblgene = "ENSG00000196101"),
        list(chr = "HSCHR6_MHC_COX_CTG1", ensemblgene = "ENSG00000231679"),
        list(chr = "HSCHR6_MHC_APD_CTG1", ensemblgene = "ENSG00000230463")
      )
    ))
  )

  expect_true(is.na(mygene_parse_hits(body, "HLA-DRB3")$ensembl_gene))
})

test_that("genomic_pos as one object, not a list, is read too", {
  # MyGene sends a single position as an object, the way it sends a single
  # Ensembl id. Here only the reference id has a position.
  body <- list(
    hits = list(list(
      symbol = "PTEN",
      ensembl = list(
        list(gene = "ENSG00000284792"),
        list(gene = "ENSG00000171862")
      ),
      genomic_pos = list(chr = "10", ensemblgene = "ENSG00000171862")
    ))
  )

  expect_identical(
    mygene_parse_hits(body, "PTEN")$ensembl_gene,
    "ENSG00000171862"
  )
})

test_that("several ids with no genomic_pos give NA, not a guess", {
  body <- list(
    hits = list(list(
      symbol = "PTEN",
      ensembl = list(
        list(gene = "ENSG00000171862"),
        list(gene = "ENSG00000284792")
      )
    ))
  )

  expect_true(is.na(mygene_parse_hits(body, "PTEN")$ensembl_gene))
})

test_that("a single id is kept wherever it sits, as before", {
  # Only a choice between several ids needs a reference chromosome. One id is
  # the only answer MyGene has, so it is kept.
  body <- list(
    hits = list(list(
      symbol = "HLA-DRB3",
      ensembl = list(gene = "ENSG00000196101"),
      genomic_pos = list(
        chr = "HSCHR6_MHC_QBL_CTG1",
        ensemblgene = "ENSG00000196101"
      )
    ))
  )

  expect_identical(
    mygene_parse_hits(body, "HLA-DRB3")$ensembl_gene,
    "ENSG00000196101"
  )
})

test_that("the batch path picks the reference id too", {
  # Both paths build their row the same way, so both are checked.
  body <- list(
    list(
      query = "PTEN",
      symbol = "PTEN",
      ensembl = list(
        list(gene = "ENSG00000171862"),
        list(gene = "ENSG00000284792")
      ),
      genomic_pos = list(
        list(chr = "10", ensemblgene = "ENSG00000171862"),
        list(chr = "HG2334_PATCH", ensemblgene = "ENSG00000284792")
      )
    ),
    list(
      query = "NF1",
      symbol = "NF1",
      ensembl = list(gene = "ENSG00000196712")
    )
  )
  out <- mygene_parse_batch(body, c("PTEN", "NF1"))

  expect_identical(out$ensembl_gene, c("ENSG00000171862", "ENSG00000196712"))
})

test_that("genomic_pos is requested, both the chromosome and the id", {
  reset_transport()
  url <- NULL
  fields <- NULL
  httr2::local_mocked_responses(function(req) {
    if (is.null(req$body)) {
      url <<- req$url
      return(mock_json('{"hits":[]}'))
    }
    fields <<- req$body$data$fields
    mock_json('[{"query":"PTEN","notfound":true}]')
  })

  # A symbol goes out as a POST and an id as a GET. Both ask for the fields.
  mygene_gene("PTEN")
  mygene_gene("ENSG00000171862")

  expect_match(fields, "genomic_pos.chr", fixed = TRUE)
  expect_match(fields, "genomic_pos.ensemblgene", fixed = TRUE)
  expect_match(url, "genomic_pos.chr", fixed = TRUE)
  expect_match(url, "genomic_pos.ensemblgene", fixed = TRUE)
})

# --- The batch client and its chunking ---------------------------------------

# A mock that answers each batch POST with one hit per query it was sent,
# echoing the query the way MyGene does. `fail_when` makes a chunk fail with
# `fail_status`.
mygene_chunk_mock <- function(
  seen,
  fail_when = function(queries) FALSE,
  fail_status = 503L
) {
  function(req) {
    queries <- unlist(req$body$data$q, use.names = FALSE)
    seen$calls <- c(seen$calls, list(queries))
    if (isTRUE(fail_when(queries))) {
      return(httr2::response(status_code = fail_status))
    }
    hits <- lapply(queries, function(query) {
      list(query = query, symbol = query, entrezgene = paste0("id_", query))
    })
    mock_json(jsonlite::toJSON(hits, auto_unbox = TRUE))
  }
}

test_that("mygene_genes returns one row per input in input order", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(mygene_chunk_mock(seen))

  res <- mygene_genes(c("TP53", "BRCA1", "EGFR"))

  expect_true(res$ok)
  expect_length(seen$calls, 1)
  out <- biohttp::body_or_null(res)
  expect_identical(out$symbol, c("TP53", "BRCA1", "EGFR"))
  expect_identical(out$entrez, c("id_TP53", "id_BRCA1", "id_EGFR"))
})

test_that("the batch is chunked at the MyGene limit", {
  # 1001 identifiers is two requests: 1000 and 1. MyGene answers a body over
  # the limit with an error instead of a truncated result.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(mygene_chunk_mock(seen))
  symbols <- paste0("G", seq_len(MYGENE_BATCH + 1L))

  res <- mygene_genes(symbols)

  expect_true(res$ok)
  expect_identical(lengths(seen$calls), c(1000L, 1L))
  out <- biohttp::body_or_null(res)
  expect_identical(nrow(out), MYGENE_BATCH + 1L)
  expect_identical(out$symbol, symbols)
  expect_identical(out$entrez, paste0("id_", symbols))
})

test_that("the limit matches the documented one", {
  expect_identical(MYGENE_BATCH, 1000L)
})

test_that("chunks merge in input order even when a later chunk answers first", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(mygene_chunk_mock(seen))

  res <- mygene_genes(c("A", "B", "C", "D", "E"), chunk_size = 2)

  expect_length(seen$calls, 3)
  expect_identical(
    biohttp::body_or_null(res)$symbol,
    c("A", "B", "C", "D", "E")
  )
})

test_that("a failed chunk becomes NA rows instead of failing the call", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(mygene_chunk_mock(
    seen,
    fail_when = function(queries) "C" %in% queries
  ))

  res <- mygene_genes(c("A", "B", "C", "D", "E"), chunk_size = 2)

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$symbol, c("A", "B", "C", "D", "E"))
  expect_identical(out$entrez, c("id_A", "id_B", NA, NA, "id_E"))
  reset_transport()
})

test_that("when every chunk fails the envelope passes straight through", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 503)
  })

  res <- mygene_genes(c("TP53", "BRCA1"))

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$source, "MyGene")
  reset_transport()
})

test_that("a chunk size over the limit is refused", {
  reset_transport()
  expect_error(
    mygene_genes("TP53", chunk_size = MYGENE_BATCH + 1L),
    "chunk_size"
  )
})

test_that("duplicates and blanks are sent once and still fill every row", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(mygene_chunk_mock(seen))

  res <- mygene_genes(c("TP53", "  ", "TP53"))

  expect_identical(seen$calls[[1]], "TP53")
  out <- biohttp::body_or_null(res)
  expect_identical(nrow(out), 3L)
  expect_identical(out$entrez, c("id_TP53", NA, "id_TP53"))
})

# --- A failed chunk is not a miss --------------------------------------------

test_that("a row from a failed chunk carries the failing status", {
  # A failed chunk and a gene MyGene does not know both give a row of NA under
  # an ok envelope, so only `status` tells an outage from a miss.
  skip_if_not_installed("jsonlite")
  reset_transport()
  withr::local_envvar(BIOHTTP_RATELIMIT_DEFAULT_PAUSE = "0")
  withr::defer(reset_transport())
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(mygene_chunk_mock(
    seen,
    fail_when = function(queries) "C" %in% queries,
    fail_status = 429L
  ))

  res <- mygene_genes(
    c("A", "B", "C", "D", "E"),
    chunk_size = 2,
    max_tries = 1
  )

  expect_identical(res$status, "ok")
  out <- biohttp::body_or_null(res)
  expect_identical(
    out$status,
    c("ok", "ok", "rate_limited", "rate_limited", "ok")
  )
  expect_identical(out$entrez, c("id_A", "id_B", NA, NA, "id_E"))
  reset_transport()
})

test_that("a miss keeps status ok and a blank is no_data", {
  # Not found is an answer, so a miss in an answered chunk is ok. A blank is
  # never sent, so it is no_data, as in gnomad_constraints().
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '[{"query":"TP53","symbol":"TP53","entrezgene":"7157"},',
      '{"query":"NOPE","notfound":true}]'
    ))
  })

  out <- biohttp::body_or_null(mygene_genes(c("TP53", "NOPE", "  ")))

  expect_identical(out$status, c("ok", "ok", "no_data"))
  expect_identical(out$entrez, c("7157", NA, NA))
})

test_that("a failed chunk and a blank have no candidates", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  withr::defer(reset_transport())
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(mygene_chunk_mock(
    seen,
    fail_when = function(queries) "C" %in% queries
  ))

  out <- biohttp::body_or_null(
    mygene_genes(c("A", "B", "C", "  "), chunk_size = 2)
  )

  expect_identical(out$status, c("ok", "ok", "error", "no_data"))
  expect_identical(out$candidate_symbols, rep(NA_character_, 4L))
})

# --- Versioned Ensembl gene ids ----------------------------------------------

test_that("a versioned Ensembl id is looked up without its version", {
  # Ensembl and VEP write ENSG00000141510.17. MyGene indexes the bare id and
  # finds nothing for the versioned one, so the version is dropped first.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"hits":[{"symbol":"TP53","entrezgene":"7157"}]}')
  })

  res <- mygene_gene("ENSG00000141510.17")

  expect_identical(res$status, "ok")
  expect_match(url, "ensembl.gene%3AENSG00000141510&", fixed = TRUE)
  expect_identical(
    mygene_query_term("ENSG00000141510.17"),
    "ensembl.gene:ENSG00000141510"
  )
})

test_that("the batch sends the bare id and keeps the row in place", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(mygene_chunk_mock(seen))

  res <- mygene_genes(c("TP53", "ENSG00000141510.17", "EGFR"))

  expect_identical(seen$calls[[1]], c("TP53", "ENSG00000141510", "EGFR"))
  out <- biohttp::body_or_null(res)
  expect_identical(
    out$entrez,
    c("id_TP53", "id_ENSG00000141510", "id_EGFR")
  )
})

test_that("a versioned id MyGene does not know keeps the caller's id", {
  body <- list(list(query = "ENSG00000999999", notfound = TRUE))
  out <- mygene_parse_batch(body, "ENSG00000999999.3")

  expect_identical(out$symbol, "ENSG00000999999.3")
  expect_true(is.na(out$entrez))
})

# --- One gene, not a vector --------------------------------------------------

test_that("more than one gene is refused before any request", {
  # Without the check it stops with "the condition has length > 1", which
  # does not say what went wrong.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"hits":[]}')
  })

  expect_error(mygene_gene(c("TP53", "BRCA1")), "batch function")
  expect_identical(calls, 0L)
})
