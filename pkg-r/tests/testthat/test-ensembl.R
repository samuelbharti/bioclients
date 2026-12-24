# --- The recorded fixture ---------------------------------------------------

test_that("the recorded Ensembl VEP fixture parses as expected", {
  body <- read_fixture("ensembl_vep_rs113488022.json")
  out <- ensembl_parse_vep(body)

  expect_identical(out$most_severe, "missense_variant")
  expect_identical(out$assembly, "GRCh38")
  expect_s3_class(out$consequences, "tbl_df")
  expect_identical(out$consequences$gene[1], "BRAF")
  expect_identical(out$consequences$transcript[1], "ENST00000288602")
  expect_identical(out$consequences$impact[1], "MODERATE")
})

test_that("the SIFT and PolyPhen calls come through", {
  body <- read_fixture("ensembl_vep_rs113488022.json")
  out <- ensembl_parse_vep(body)$consequences

  expect_identical(out$sift[1], "deleterious_low_confidence")
  expect_identical(out$polyphen[1], "possibly_damaging")
})

# --- Trap: an rsID covers several alleles ------------------------------------

test_that("each consequence row says which allele it is for", {
  # rs113488022 is A/C/G/T, and Ensembl lists every transcript once per
  # alternate allele. The reply is trimmed to two transcripts.
  body <- read_fixture("ensembl_vep_rs113488022_alleles.json")
  out <- ensembl_parse_vep(body[[1]])

  expect_identical(out$allele_string, "A/C/G/T")
  expect_identical(nrow(out$consequences), 6L)
  expect_identical(
    out$consequences$variant_allele,
    rep(c("C", "G", "T"), 2)
  )
  # One allele of one transcript is one row.
  braf_t <- out$consequences[
    out$consequences$transcript == "ENST00000646891" &
      out$consequences$variant_allele == "T",
  ]
  expect_identical(nrow(braf_t), 1L)
  expect_identical(braf_t$consequence, "missense_variant")
})

test_that("a record with no allele fields gives NA for them", {
  out <- ensembl_parse_vep(list(
    most_severe_consequence = "missense_variant",
    transcript_consequences = list(list(transcript_id = "ENST1"))
  ))

  expect_true(is.na(out$allele_string))
  expect_true(is.na(out$consequences$variant_allele))
})

test_that("a most severe consequence of ? is NA", {
  # The reply for the COSMIC id COSV56056643: no alleles Ensembl can read, a
  # consequence of "?" and no transcripts.
  body <- read_fixture("ensembl_vep_cosv56056643.json")
  expect_identical(body[[1]]$most_severe_consequence, "?")

  out <- ensembl_parse_vep(body[[1]])
  expect_true(is.na(out$most_severe))
  expect_identical(out$allele_string, "COSMIC_MUTATION")
  expect_null(out$consequences)
})

# --- Trap: an rsID sits at several locations ---------------------------------

test_that("the record on a reference chromosome is used, wherever it is listed", {
  # rs9264942 is on chromosome 6 and on alternate MHC haplotypes. The reply is
  # trimmed to chromosome 6 and two of the haplotypes. The DBB haplotype has
  # the alleles the other way round and another consequence.
  body <- read_fixture("ensembl_vep_rs9264942.json")
  regions <- vapply(body, function(record) record$seq_region_name, character(1))
  expect_identical(
    regions,
    c("6", "HSCHR6_MHC_COX_CTG1", "HSCHR6_MHC_DBB_CTG1")
  )

  expect_identical(ensembl_first_record(body)$seq_region_name, "6")
  # The order of the records is not promised.
  expect_identical(ensembl_first_record(rev(body))$seq_region_name, "6")
  # With no record on a reference chromosome, the first one is used.
  expect_identical(
    ensembl_first_record(body[2:3])$seq_region_name,
    "HSCHR6_MHC_COX_CTG1"
  )
})

test_that("ensembl_vep_id reports the reference location of an MHC rsID", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  body <- rev(read_fixture("ensembl_vep_rs9264942.json"))
  expect_identical(body[[1]]$seq_region_name, "HSCHR6_MHC_DBB_CTG1")
  httr2::local_mocked_responses(function(req) {
    mock_json(jsonlite::toJSON(body, auto_unbox = TRUE))
  })

  out <- biohttp::body_or_null(ensembl_vep_id("rs9264942"))

  expect_identical(out$allele_string, "T/C")
  expect_identical(out$most_severe, "intron_variant")
  expect_identical(nrow(out$consequences), 3L)
  expect_identical(unique(out$consequences$variant_allele), "C")
})

# --- Every biotype is returned -----------------------------------------------

test_that("non-coding transcripts are kept, with their biotype", {
  # Non-coding rows are kept, so the caller decides which biotypes to show.
  consequences <- list(
    list(transcript_id = "ENST1", biotype = "protein_coding"),
    list(transcript_id = "ENST2", biotype = "retained_intron")
  )
  out <- ensembl_parse_consequences(consequences)

  expect_identical(nrow(out), 2L)
  expect_identical(out$biotype, c("protein_coding", "retained_intron"))
})

test_that("several consequence terms on one transcript are all kept", {
  # Taking only the first term would drop the rest with no warning.
  consequences <- list(list(
    transcript_id = "ENST1",
    consequence_terms = list("splice_region_variant", "intron_variant")
  ))
  out <- ensembl_parse_consequences(consequences)

  expect_identical(out$consequence, "splice_region_variant, intron_variant")
})

test_that("no consequences is NULL", {
  expect_null(ensembl_parse_consequences(list()))
  expect_null(ensembl_parse_consequences(NULL))
  expect_null(ensembl_parse_vep(list()))
})

# --- Trap: exon numbering follows the strand ---------------------------------

test_that("minus-strand exons are numbered from the highest coordinate", {
  # Exon 1 is the first one transcribed. On the minus strand that is the
  # highest genomic coordinate. Numbering by coordinate alone puts exon 1 at
  # the wrong end of every minus-strand gene, and the result looks fine.
  record <- list(
    seq_region_name = "17",
    Transcript = list(list(
      id = "ENST1",
      is_canonical = 1,
      strand = -1,
      Exon = list(
        list(start = 800, end = 900),
        list(start = 400, end = 500),
        list(start = 1, end = 100)
      )
    ))
  )
  out <- ensembl_parse_gene_model(record)

  expect_identical(out$exons$start, c(1, 400, 800))
  expect_identical(out$exons$number, c(3L, 2L, 1L))
})

test_that("plus-strand exons are numbered from the lowest coordinate", {
  record <- list(
    Transcript = list(list(
      id = "ENST1",
      is_canonical = 1,
      strand = 1,
      Exon = list(list(start = 800, end = 900), list(start = 1, end = 100))
    ))
  )
  out <- ensembl_parse_gene_model(record)

  expect_identical(out$exons$start, c(1, 800))
  expect_identical(out$exons$number, c(1L, 2L))
})

# --- Transcript choice -------------------------------------------------------

test_that("the canonical transcript wins", {
  record <- list(
    Transcript = list(
      list(
        id = "ENST_other",
        strand = 1,
        Exon = list(list(start = 1, end = 2))
      ),
      list(
        id = "ENST_canonical",
        is_canonical = 1,
        strand = 1,
        Exon = list(list(start = 5, end = 6))
      )
    )
  )
  expect_identical(
    ensembl_parse_gene_model(record)$transcript,
    "ENST_canonical"
  )
})

test_that("with no canonical flag the first transcript is used", {
  record <- list(
    Transcript = list(
      list(id = "ENST_first", strand = 1, Exon = list(list(start = 1, end = 2)))
    )
  )
  expect_identical(ensembl_parse_gene_model(record)$transcript, "ENST_first")
})

test_that("a record with no transcripts or no exons is NULL", {
  expect_null(ensembl_parse_gene_model(list()))
  expect_null(ensembl_parse_gene_model(list(Transcript = list())))
  expect_null(ensembl_parse_gene_model(list(
    Transcript = list(
      list(id = "ENST1", Exon = list())
    )
  )))
})

test_that("an exon with no coordinates is dropped", {
  record <- list(
    Transcript = list(list(
      id = "ENST1",
      strand = 1,
      Exon = list(list(start = 1, end = 100), list(end = 200))
    ))
  )
  expect_identical(nrow(ensembl_parse_gene_model(record)$exons), 1L)
})

# --- The response shape ------------------------------------------------------

test_that("an array body and a single-record body both work", {
  # The endpoint answers with an array, but the stored response is a bare
  # record. Taking [[1]] blindly on a record returns its first field, which
  # parses to a row of NA, not to an error.
  record <- read_fixture("ensembl_vep_rs113488022.json")

  expect_identical(ensembl_first_record(list(record)), record)
  expect_identical(ensembl_first_record(record), record)
  expect_null(ensembl_first_record(list()))
})

test_that("the client reads a single-record body correctly", {
  reset_transport()
  body <- paste(
    '{"most_severe_consequence":"missense_variant","assembly_name":"GRCh38",',
    '"transcript_consequences":[{"gene_symbol":"BRAF"}]}',
    sep = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(body))

  out <- biohttp::body_or_null(ensembl_vep_id("rs113488022"))

  expect_identical(out$most_severe, "missense_variant")
  expect_identical(out$consequences$gene[1], "BRAF")
})

# --- The client half ---------------------------------------------------------

test_that("expand=1 is sent, or the model comes back empty", {
  # Without it Ensembl returns a bare gene record with no Transcript array.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"Transcript":[]}')
  })

  ensembl_gene_model("ENSG00000157764")

  expect_match(url, "lookup/id/ENSG00000157764", fixed = TRUE)
  expect_match(url, "expand=1", fixed = TRUE)
})

test_that("the variant id goes into the VEP path", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json("[]")
  })

  ensembl_vep_id("rs113488022")

  expect_match(url, "vep/human/id/rs113488022", fixed = TRUE)
})

test_that("the version of a gene id is dropped before the lookup", {
  # Ensembl answers lookup/id/ENSG00000157764.14 with HTTP 400.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('{"Transcript":[]}')
  })

  ensembl_gene_model("ENSG00000157764.14")
  ensembl_gene_model(" ENSMUSG00000059552.14 ")

  expect_match(urls[[1]], "lookup/id/ENSG00000157764?", fixed = TRUE)
  expect_match(urls[[2]], "lookup/id/ENSMUSG00000059552?", fixed = TRUE)
})

test_that("a transcript id is no_data with the reason and is never sent", {
  # Ensembl answers a transcript id with a transcript record, which has no
  # Transcript array, so the model came out empty with no reason given.
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json('{"Transcript":[]}')
  })

  for (id in c("ENST00000646891", "ENST00000646891.2")) {
    res <- ensembl_gene_model(id)
    expect_identical(res$status, "no_data")
    expect_match(res$detail, "has to be an Ensembl gene id", fixed = TRUE)
    expect_match(res$detail, paste(id, "is a transcript id"), fixed = TRUE)
  }
  expect_false(called)
})

test_that("a gene tree id is not called a transcript id", {
  # ENSGT00390000000000 is a gene tree id. Only ENST and digits is read as a
  # transcript id. Every id here is no_data and is never sent.
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json('{"Transcript":[]}')
  })

  for (id in c(
    "ENSGT00390000000000",
    "ENSMUST00000002487",
    "ENSP00000419060"
  )) {
    res <- ensembl_gene_model(id)
    expect_identical(res$status, "no_data")
    expect_identical(
      res$detail,
      "an Ensembl gene id is required for the gene model"
    )
  }
  expect_false(called)
})

test_that("a malformed id never reaches the network", {
  reset_transport()
  expect_identical(ensembl_vep_id("rs1/../../x")$status, "no_data")
  expect_identical(ensembl_vep_id("")$status, "no_data")
  expect_identical(ensembl_gene_model("BRAF")$status, "no_data")
  expect_identical(ensembl_gene_model(NULL)$status, "no_data")
})

# --- One value per call ------------------------------------------------------

test_that("more than one id is refused before any request", {
  # Without the check, a vector fails with "the condition has length > 1".
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("[]")
  })

  expect_error(
    ensembl_vep_id(c("rs113488022", "rs121913529")),
    "`rsid` expects one value"
  )
  expect_error(
    ensembl_gene_model(c("ENSG00000157764", "ENSG00000141510")),
    "`gene_id` expects one value"
  )
  expect_identical(calls, 0L)
})

test_that("an empty vector is no_data, not an error", {
  reset_transport()
  expect_identical(ensembl_vep_id(character())$status, "no_data")
  expect_identical(ensembl_gene_model(character())$status, "no_data")
})
