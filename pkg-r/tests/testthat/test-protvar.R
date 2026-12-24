# --- The recorded fixtures --------------------------------------------------

test_that("the recorded ProtVar function fixture parses to clean prose", {
  body <- read_fixture("protvar_function_p04637_175.json")
  out <- protvar_parse_function(body)

  expect_type(out, "character")
  expect_match(out, "Multifunctional transcription factor")
  # The citations that dominated the raw comment are gone.
  expect_false(grepl("PubMed:", out, fixed = TRUE))
})

test_that("the recorded ProtVar population fixture parses to variants", {
  body <- read_fixture("protvar_population_p04637_175.json")
  out <- protvar_parse_population(body)

  expect_s3_class(out, "tbl_df")
  expect_true("Cys" %in% out$change)
  expect_identical(out$sources[out$change == "Cys"], "NCI-TCGA")
})

# --- Sources are deduplicated ------------------------------------------------

test_that("a source repeated per supporting record is reported once", {
  # A variant carries one cross-reference per record, so the same database
  # recurs many times. The fixture lists NCI-TCGA four times for one change.
  # Reporting them raw makes a single source look like corroboration.
  body <- read_fixture("protvar_population_p04637_175.json")
  raw <- body$variants[[1]]$xrefs

  expect_true(length(raw) > 1)
  expect_identical(protvar_parse_population(body)$sources[1], "NCI-TCGA")
})

test_that("several distinct sources are joined", {
  body <- list(
    variants = list(list(
      alternativeSequence = "Cys",
      xrefs = list(list(name = "NCI-TCGA"), list(name = "ClinVar"))
    ))
  )
  expect_identical(
    protvar_parse_population(body)$sources,
    "NCI-TCGA, ClinVar"
  )
})

# --- Citation stripping ------------------------------------------------------

test_that("citation-only parentheticals are removed whole", {
  expect_identical(
    protvar_strip_citations(
      "Induces arrest (PubMed:11025664, PubMed:12524540)."
    ),
    "Induces arrest."
  )
})

test_that("a non-citation parenthetical survives", {
  # "(By similarity)" is a real qualifier about the evidence, not noise.
  expect_identical(
    protvar_strip_citations("Binds DNA (By similarity)."),
    "Binds DNA (By similarity)."
  )
})

test_that("citations mixed into a real parenthetical are stripped in place", {
  expect_identical(
    protvar_strip_citations("Binds DNA (By similarity, PubMed:123)."),
    "Binds DNA (By similarity)."
  )
})

test_that("blank text passes through untouched", {
  expect_identical(protvar_strip_citations(""), "")
  expect_null(protvar_strip_citations(NULL))
})

# --- Position parsing --------------------------------------------------------

test_that("a position is read from every form a change arrives in", {
  expect_identical(protvar_position("p.Arg175His"), 175L)
  expect_identical(protvar_position("R175H"), 175L)
  expect_identical(protvar_position("Arg175His"), 175L)
  expect_identical(protvar_position("175"), 175L)
})

test_that("the residue is read from the change, not from the accession", {
  # An accession in front of the change has digits of its own.
  expect_identical(protvar_position("ENSP00000269305.4:p.Arg175His"), 175L)
  expect_identical(protvar_position("NP_000537.3:p.(Arg175His)"), 175L)
  expect_identical(protvar_position("P04637:p.Arg175His"), 175L)
  expect_identical(
    protvar_position("NM_000546.6(TP53):c.524G>A (p.Arg175His)"),
    175L
  )
})

test_that("the first p. that starts a word is the one read", {
  expect_identical(protvar_position("p.Arg175His; p.Arg248Gln"), 175L)
  expect_identical(protvar_position("TP53 p.R175H"), 175L)
  expect_identical(protvar_position("LRG_321p1:p.Arg175His"), 175L)
  # The p. of Hsp.70 is inside a name, so the change is read after the colon.
  expect_identical(protvar_position("Hsp.70:R10K"), 10L)
})

test_that("a change that is not on a protein has no residue", {
  expect_identical(protvar_position("NM_000546.6:c.524G>A"), NA_integer_)
  expect_identical(protvar_position("c.524G>A"), NA_integer_)
  expect_identical(protvar_position("NC_000017.11:g.7675088C>T"), NA_integer_)
  expect_identical(protvar_position("NR_002819.5:n.956T>A"), NA_integer_)
  expect_identical(protvar_position("NC_012920.1:m.3243A>G"), NA_integer_)
  expect_identical(protvar_position("NM_000546.6:r.524g>a"), NA_integer_)
})

test_that("a transcript change after a gene name has no residue", {
  # With a space in place of the colon the c. is in the middle of the text.
  expect_identical(protvar_position("TP53 c.524G>A"), NA_integer_)
  expect_identical(protvar_position("TP53 (NM_000546.6) c.524G>A"), NA_integer_)
  expect_identical(protvar_position("chr17 g.7675088C>T"), NA_integer_)
})

test_that("a p. in the text wins over a c. in the same text", {
  expect_identical(
    protvar_position("NM_000546.6:c.524G>A (p.Arg175His)"),
    175L
  )
  expect_identical(protvar_position("TP53 c.524G>A p.R175H"), 175L)
  expect_identical(protvar_position("p.Arg175His (c.524G>A)"), 175L)
})

test_that("a position of NA never reaches the network", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("{}")
  })

  position <- protvar_position("NM_000546.6:c.524G>A")

  expect_identical(protvar_function("P04637", position)$status, "no_data")
  expect_identical(protvar_population("P04637", position)$status, "no_data")
  expect_identical(calls, 0L)
})

test_that("with no p. the residue is read after the last colon", {
  expect_identical(protvar_position("P04637:R175H"), 175L)
  expect_identical(protvar_position("ENSP00000269305.4:Arg175His"), 175L)
})

test_that("a bare number and a frameshift give the residue", {
  expect_identical(protvar_position(175), 175L)
  expect_identical(protvar_position(175L), 175L)
  expect_identical(protvar_position("p.Gln1756ProfsTer74"), 1756L)
})

test_that("a string with no number yields NULL", {
  expect_null(protvar_position("no digits"))
  expect_null(protvar_position(""))
  expect_null(protvar_position(NULL))
})

# --- Empty results -----------------------------------------------------------

test_that("no function comment is NA and no variants is NULL", {
  expect_true(is.na(protvar_parse_function(list(comments = list()))))
  expect_true(is.na(protvar_parse_function(list())))
  expect_null(protvar_parse_population(list(variants = list())))
})

# --- The client half ---------------------------------------------------------

test_that("the two endpoints are separate calls, not one combined one", {
  # A caller usually wants one of them, so asking for one makes one request.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('{"comments":[{"type":"FUNCTION","text":[{"value":"x"}]}]}')
  })

  protvar_function("P04637", 175)

  expect_length(urls, 1)
  expect_match(urls[1], "function/P04637/175")
})

test_that("a bad accession or position never reaches the network", {
  reset_transport()
  expect_identical(protvar_function("", 175)$status, "no_data")
  expect_identical(protvar_function("P04637", NA)$status, "no_data")
  expect_identical(protvar_population("P04637", "nope")$status, "no_data")
})

# --- An isoform accession ----------------------------------------------------

test_that("an isoform accession is no_data and never reaches the network", {
  # ProtVar answers /function/P04637-2/175 with HTTP 404 and
  # /population/P04637-2/175 with an empty variant list.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("{}")
  })

  fun <- protvar_function("P04637-2", 175)
  pop <- protvar_population("P04637-2", 175)

  expect_identical(fun$status, "no_data")
  expect_identical(pop$status, "no_data")
  expect_match(fun$detail, "canonical accession")
  expect_match(pop$detail, "canonical accession")
  expect_match(pop$detail, "P04637", fixed = TRUE)
  expect_identical(calls, 0L)
})

# --- A position that is not a residue ----------------------------------------

test_that("a position past the end of the protein has no function text", {
  # The response to protvar_function("P04637", 9999). ProtVar sends the
  # function of the protein for any position, with the sequence length, 393.
  reset_transport()
  body <- read_fixture_text("protvar_function_p04637_9999.json")
  httr2::local_mocked_responses(function(req) mock_json(body))

  res <- protvar_function("P04637", 9999)

  expect_identical(res$status, "no_data")
  expect_null(res$data)
  expect_match(res$detail, "9999", fixed = TRUE)
  expect_match(res$detail, "393", fixed = TRUE)
})

test_that("the last residue of the protein gives the function text", {
  # The same body with the position ProtVar echoes set to the last residue.
  reset_transport()
  body <- read_fixture_text("protvar_function_p04637_9999.json")
  body <- sub('"position":9999', '"position":393', body, fixed = TRUE)
  httr2::local_mocked_responses(function(req) mock_json(body))

  res <- protvar_function("P04637", 393)

  expect_identical(res$status, "ok")
  expect_match(res$data, "Multifunctional transcription factor")
})

test_that("a body with no sequence length is not checked for the end", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"comments":[{"type":"FUNCTION","text":[{"value":"x"}]}]}')
  })

  expect_identical(protvar_function("P04637", 9999)$status, "ok")
})

test_that("a position below 1 never reaches the network", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("{}")
  })

  expect_identical(protvar_function("P04637", 0)$status, "no_data")
  expect_identical(protvar_population("P04637", -5)$status, "no_data")
  expect_identical(calls, 0L)
})
