# --- Recorded fixture --------------------------------------------------------

test_that("the recorded MyVariant batch fixture parses as expected", {
  body <- read_fixture("myvariant_batch.json")
  ids <- vapply(body, function(record) record$query, character(1))
  out <- myvariant_parse_batch(body, ids)

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), length(ids))
  expect_identical(out$id[1], "chr17:g.7676154G>C")
  expect_identical(out$gene[1], "TP53")
})

# --- Trap one: CADD's rankscore key ------------------------------------------

test_that("CADD is read from raw_rankscore, which is the only key there is", {
  # Every other dbNSFP predictor is <name>.rankscore. CADD is
  # cadd.raw_rankscore, and there is no plain cadd.rankscore. Following the
  # pattern gives NA for CADD on every variant, with no error.
  body <- read_fixture("myvariant_batch.json")
  raw <- body[[1]]$dbnsfp$cadd

  expect_true("raw_rankscore" %in% names(raw))
  expect_false("rankscore" %in% names(raw))

  out <- myvariant_parse_batch(body, body[[1]]$query)
  expect_equal(out$cadd[1], raw$raw_rankscore)
  expect_false(is.na(out$cadd[1]))
})

test_that("the other predictors do use plain rankscore", {
  # The asymmetry comes from dbNSFP itself.
  record <- list(
    dbnsfp = list(
      clinpred = list(rankscore = 0.5),
      revel = list(rankscore = 0.6),
      alphamissense = list(rankscore = 0.7),
      cadd = list(raw_rankscore = 0.8)
    )
  )
  out <- myvariant_parse_record(record)

  expect_equal(out$clinpred, 0.5)
  expect_equal(out$revel, 0.6)
  expect_equal(out$alphamissense, 0.7)
  expect_equal(out$cadd, 0.8)
})

# --- Trap two: assembly=hg38 -------------------------------------------------

test_that("assembly=hg38 is always sent", {
  # Omit it and MyVariant answers 200 with notfound for every GRCh38 variant.
  # Nothing errors and nothing warns; a whole cohort disappears.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json("[]")
  })

  myvariant_variants("chr17:g.7676154G>C")

  expect_match(urls[1], "assembly=hg38", fixed = TRUE)
})

test_that("notfound is no_data for that row, not an error for the call", {
  # MyVariant reports an unknown variant as 200 + notfound. That is the source
  # saying it has nothing, which is different from the call failing.
  body <- list(
    list(query = "chr1:g.1A>T", notfound = TRUE),
    list(query = "chr2:g.2C>G", dbnsfp = list(genename = list("BRCA2")))
  )
  out <- myvariant_parse_batch(body, c("chr1:g.1A>T", "chr2:g.2C>G"))

  expect_identical(nrow(out), 2L)
  expect_true(is.na(out$gene[1]))
  expect_identical(out$gene[2], "BRCA2")
})

test_that("a variant absent from the response keeps its row", {
  # Dropping it would shift every row after it onto the wrong variant.
  body <- list(list(query = "chr2:g.2C>G", dbnsfp = list(genename = list("X"))))
  out <- myvariant_parse_batch(body, c("chr1:g.1A>T", "chr2:g.2C>G"))

  expect_identical(out$id, c("chr1:g.1A>T", "chr2:g.2C>G"))
  expect_true(is.na(out$gene[1]))
})

# --- The batch cap -----------------------------------------------------------

test_that("the cap matches the service limit", {
  expect_identical(MYVARIANT_BATCH, 1000L)
})

# A mock that answers each batch POST with one record per id it was sent,
# echoing the id as `query` the way MyVariant does. `fail_when` makes a chunk
# fail.
myvariant_chunk_mock <- function(seen, fail_when = function(ids) FALSE) {
  function(req) {
    ids <- strsplit(req$body$data$ids, ",", fixed = TRUE)[[1]]
    seen$calls <- c(seen$calls, list(ids))
    if (isTRUE(fail_when(ids))) {
      return(httr2::response(status_code = 503))
    }
    records <- lapply(ids, function(id) {
      list(query = id, dbnsfp = list(genename = list(paste0("g_", id))))
    })
    mock_json(jsonlite::toJSON(records, auto_unbox = TRUE))
  }
}

test_that("more than 1000 ids is split into requests of at most 1000", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(myvariant_chunk_mock(seen))
  ids <- paste0("chr1:g.", seq_len(MYVARIANT_BATCH + 1L), "A>T")

  res <- myvariant_variants(ids)

  expect_true(res$ok)
  expect_identical(lengths(seen$calls), c(1000L, 1L))
  out <- biohttp::body_or_null(res)
  expect_identical(out$id, ids)
  expect_identical(out$gene, paste0("g_", ids))
})

test_that("chunks merge back in input order", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(myvariant_chunk_mock(seen))
  ids <- c("chr1:g.1A>T", "chr2:g.2A>T", "chr3:g.3A>T", "chr4:g.4A>T", "c5")

  out <- biohttp::body_or_null(myvariant_variants(ids, chunk_size = 2))

  expect_length(seen$calls, 3)
  expect_identical(out$id, ids)
  expect_identical(out$gene, paste0("g_", ids))
})

test_that("a failed chunk becomes NA rows and says so", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(myvariant_chunk_mock(
    seen,
    fail_when = function(ids) "c3" %in% ids
  ))

  res <- myvariant_variants(c("c1", "c2", "c3"), chunk_size = 2, max_tries = 1)

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$gene, c("g_c1", "g_c2", NA))
  expect_match(res$detail, "1 of 2 requests failed")
  # The status column is what tells the failed chunk from a miss.
  expect_identical(out$status[1:2], c("ok", "ok"))
  expect_false(out$status[[3]] == "ok")
})

test_that("chunk_size outside 1 to 1000 is refused", {
  reset_transport()
  expect_error(
    myvariant_variants("chr1:g.1A>T", chunk_size = 1001),
    "chunk_size"
  )
  expect_error(myvariant_variants("chr1:g.1A>T", chunk_size = 0), "chunk_size")
})

test_that("a blank id keeps its row, so later rows stay aligned", {
  # Dropping the NA and the "" would give 2 rows for 4 inputs.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(myvariant_chunk_mock(seen))
  ids <- c("chr17:g.7676154G>C", NA, "", "chr7:g.140753336A>T")

  out <- biohttp::body_or_null(myvariant_variants(ids))

  # Only the usable ids are sent.
  expect_identical(seen$calls[[1]], ids[c(1, 4)])
  expect_identical(nrow(out), 4L)
  expect_identical(out$id, ids)
  expect_identical(
    out$gene,
    c("g_chr17:g.7676154G>C", NA, NA, "g_chr7:g.140753336A>T")
  )
  expect_identical(out$status, c("ok", "no_data", "no_data", "ok"))
})

# --- Id building -------------------------------------------------------------

test_that("an SNV becomes a substitution id", {
  expect_identical(myvariant_id("17", 7676154, "G", "C"), "chr17:g.7676154G>C")
  expect_identical(
    myvariant_id("chr17", 7676154, "G", "C"),
    "chr17:g.7676154G>C"
  )
})

test_that("a deletion and an insertion get their own forms", {
  expect_identical(myvariant_id("1", 100, "AT", "A"), "chr1:g.101del")
  expect_identical(myvariant_id("1", 100, "ATTG", "A"), "chr1:g.101_103del")
  expect_identical(myvariant_id("1", 100, "A", "AT"), "chr1:g.100_101insT")
})

test_that("a 1-bp deletion is written the way MyVariant indexes it", {
  # MyVariant finds chr13:g.32340301del and answers notfound for
  # chr13:g.32340301_32340301del, so the range form would lose every 1-bp
  # deletion.
  expect_identical(
    myvariant_id("13", 32340300, "GT", "G"),
    "chr13:g.32340301del"
  )
})

test_that("a delins or a multi-base change is written as a range", {
  # Each id is the one MyVariant files the ClinVar record under. BRAF V600K
  # is the first, and MyVariant answers notfound for g.140753336AC>TT.
  expect_identical(
    myvariant_id("7", 140753336, "AC", "TT"),
    "chr7:g.140753336_140753337delinsTT"
  )
  expect_identical(
    myvariant_id("7", 92226563, "ATT", "TG"),
    "chr7:g.92226563_92226565delinsTG"
  )
  # One base replaced by several keeps the range form, with the same start
  # and end.
  expect_identical(
    myvariant_id("7", 128830784, "C", "TCT"),
    "chr7:g.128830784_128830784delinsTCT"
  )
})

test_that("a change with no anchor base is a delins, not a deletion", {
  # TTT to A removes three bases and adds one. A is not the first base of
  # TTT, so no base is an anchor, and g.117611799_117611800del is another
  # variant.
  expect_identical(
    myvariant_id("7", 117611798, "TTT", "A"),
    "chr7:g.117611798_117611800delinsA"
  )
  expect_identical(myvariant_id("1", 100, "A", "TG"), "chr1:g.100_100delinsTG")
})

test_that("an allele that is not a run of bases gets an NA id", {
  # VCF writes a spanning deletion as * and a structural variant as a name
  # in angle brackets. Neither can be written as an HGVS id.
  expect_identical(myvariant_id("1", 100, "A", "*"), NA_character_)
  expect_identical(myvariant_id("1", 100, "A", "<DEL>"), NA_character_)
  expect_identical(myvariant_id("1", 100, "AT", "."), NA_character_)
  expect_identical(
    myvariant_id("1", c(100, 200), c("A", "A"), c("<INS>", "t")),
    c(NA, "chr1:g.200A>T")
  )
})

test_that("myvariant_id builds one id per row for a batch", {
  expect_identical(
    myvariant_id(c("1", "2"), c(100, 200), c("A", "C"), c("T", "G")),
    c("chr1:g.100A>T", "chr2:g.200C>G")
  )
  expect_identical(
    myvariant_id("1", c(100, 200, 300), c("A", "AT", "A"), c("T", "A", "AT")),
    c("chr1:g.100A>T", "chr1:g.201del", "chr1:g.300_301insT")
  )
  expect_identical(
    myvariant_id("1", c(100, 200), c("AC", "A"), c("TT", "T")),
    c("chr1:g.100_101delinsTT", "chr1:g.200A>T")
  )
})

test_that("a row with a missing part gets an NA id", {
  expect_identical(
    myvariant_id(c("1", "2"), c(100, NA), c("A", "C"), c("T", "G")),
    c("chr1:g.100A>T", NA)
  )
})

test_that("parts of different lengths are refused", {
  expect_error(
    myvariant_id(c("1", "2"), c(1, 2, 3), "A", "T"),
    "same length"
  )
})

# --- Field shapes ------------------------------------------------------------

test_that("a per-transcript genename array reduces to one symbol", {
  record <- list(dbnsfp = list(genename = list("TP53", "TP53", "TP53")))
  expect_identical(myvariant_parse_record(record)$gene, "TP53")
})

# The stored batch answer for CFTR F508del, BRAF V600E, a PMF1 variant, BRAF
# V600K and F5 Leiden, by id.
myvariant_sig_gene_records <- function() {
  body <- read_fixture("myvariant_sig_gene.json")
  names(body) <- vapply(body, function(record) record$query, character(1))
  body
}

test_that("gene is the name most transcripts carry", {
  # dbNSFP lists the readthrough gene PMF1-BGLAP on 4 transcripts before PMF1
  # on 20.
  records <- myvariant_sig_gene_records()
  expect_identical(
    myvariant_parse_record(records[["chr1:g.156213055G>C"]])$gene,
    "PMF1"
  )
  tie <- list(dbnsfp = list(genename = list("B", "A", "A", "B")))
  expect_identical(myvariant_parse_record(tie)$gene, "B")
})

test_that("clinvar_sig lists every classification, most frequent first", {
  # CFTR F508del has 18 RCVs. The first says risk factor and 14 say
  # Pathogenic. Risk factor is listed before Likely pathogenic, so it comes
  # first of the two values that appear once.
  records <- myvariant_sig_gene_records()
  expect_identical(
    myvariant_parse_record(
      records[["chr7:g.117559591_117559593del"]]
    )$clinvar_sig,
    "Pathogenic; drug response; risk factor; Likely pathogenic"
  )
})

test_that("clinvar_sig lists the somatic classifications with the others", {
  # BRAF V600E has 13 RCVs that say Pathogenic and 13 that say Tier I -
  # Strong, a clinical impact tier. Pathogenic is listed first.
  records <- myvariant_sig_gene_records()
  expect_identical(
    myvariant_parse_record(records[["chr7:g.140753336A>T"]])$clinvar_sig,
    paste(
      "Pathogenic",
      "Tier I - Strong",
      "Tier II - Potential",
      "Likely pathogenic",
      "Oncogenic",
      "not provided",
      "Uncertain significance",
      sep = "; "
    )
  )
  expect_identical(
    myvariant_parse_record(
      records[["chr7:g.140753336_140753337delinsTT"]]
    )$clinvar_sig,
    "Tier I - Strong; Uncertain significance"
  )
})

test_that("a variant with one RCV reads as that RCV", {
  one_rcv <- function(value) {
    list(clinvar = list(rcv = list(clinical_significance = value)))
  }
  for (value in c(
    "Oncogenic",
    "Tier I - Strong",
    "Likely oncogenic",
    "Pathogenic",
    "Pathogenic; risk factor",
    "Pathogenic/Pathogenic, low penetrance"
  )) {
    expect_identical(myvariant_parse_record(one_rcv(value))$clinvar_sig, value)
  }
})

test_that("an RCV with two classifications counts toward each", {
  # One RCV of F5 Leiden says "Pathogenic; risk factor".
  records <- myvariant_sig_gene_records()
  expect_identical(
    myvariant_parse_record(records[["chr1:g.169549811C>T"]])$clinvar_sig,
    paste(
      "Pathogenic",
      "risk factor",
      "Pathogenic/Pathogenic, low penetrance",
      "Uncertain significance",
      "drug response",
      sep = "; "
    )
  )
})

test_that("clinvar significance reads both the list and the scalar shape", {
  many <- list(
    clinvar = list(
      rcv = list(
        list(clinical_significance = "Benign"),
        list(clinical_significance = "Pathogenic")
      )
    )
  )
  one <- list(clinvar = list(rcv = list(clinical_significance = "Pathogenic")))

  expect_identical(
    myvariant_parse_record(many)$clinvar_sig,
    "Benign; Pathogenic"
  )
  expect_identical(myvariant_parse_record(one)$clinvar_sig, "Pathogenic")
})

# --- Duplications ------------------------------------------------------------

# The three insertions the stored answer is for. BRCA1 c.5266dup is the
# first: MyVariant has its ClinVar record under the dup id. The second is an
# insertion with its own ClinVar record. The dup id of the third holds
# another duplication, of CCC.
MYVARIANT_INSERTIONS <- c(
  "chr17:g.43057062_43057063insG",
  "chr13:g.32340728_32340729insT",
  "chr17:g.47209521_47209522insC"
)

test_that("an insertion reads ClinVar from the dup record of the same change", {
  body <- read_fixture("myvariant_dup.json")
  out <- myvariant_parse_batch(body, MYVARIANT_INSERTIONS)

  expect_identical(out$id, MYVARIANT_INSERTIONS)
  expect_identical(
    out$clinvar_sig,
    c(
      "Pathogenic; risk factor; no classifications from unflagged records",
      "Pathogenic",
      NA
    )
  )
})

test_that("a dup record stands in for an insertion MyVariant does not have", {
  body <- list(
    list(query = "chr1:g.100_101insCA", notfound = TRUE),
    list(
      query = "chr1:g.100_101dup",
      clinvar = list(
        ref = "T",
        alt = "TCA",
        rcv = list(clinical_significance = "Pathogenic")
      )
    )
  )
  out <- myvariant_parse_batch(
    body,
    c("chr1:g.100_101insCA", "chr1:g.100_101insC")
  )

  # The second insertion adds other bases, so the dup record is not its own.
  expect_identical(out$clinvar_sig, c("Pathogenic", NA))
})

test_that("the dup id is built for an insertion only", {
  expect_identical(
    myvariant_dup_twin(c(
      "chr17:g.43057062_43057063insG",
      "chr17:g.7676154G>C",
      "chr13:g.32340301del",
      "chr7:g.140753336_140753337delinsTT",
      NA
    )),
    c("chr17:g.43057062_43057063dup", NA, NA, NA, NA)
  )
})

test_that("an insertion goes out with its dup id and the ClinVar alleles", {
  reset_transport()
  stored <- read_fixture_text("myvariant_dup.json")
  seen <- new.env()
  httr2::local_mocked_responses(function(req) {
    seen$ids <- strsplit(req$body$data$ids, ",", fixed = TRUE)[[1]]
    seen$url <- req$url
    mock_json(stored)
  })

  res <- myvariant_variants(MYVARIANT_INSERTIONS)
  out <- biohttp::body_or_null(res)

  expect_identical(
    seen$ids,
    c(MYVARIANT_INSERTIONS, sub("ins[ACGT]+$", "dup", MYVARIANT_INSERTIONS))
  )
  expect_match(
    utils::URLdecode(seen$url),
    "clinvar.ref,clinvar.alt",
    fixed = TRUE
  )
  expect_identical(out$id, MYVARIANT_INSERTIONS)
  expect_identical(
    out$clinvar_sig[1:2],
    c(
      "Pathogenic; risk factor; no classifications from unflagged records",
      "Pathogenic"
    )
  )
  expect_true(is.na(out$clinvar_sig[[3]]))
  expect_identical(out$status, c("ok", "ok", "ok"))
})

test_that("an insertion and its dup id stay in one request", {
  # The pair counts as two ids, so the two substitutions go in a second
  # request.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(myvariant_chunk_mock(seen))
  ids <- c("chr1:g.100_101insT", "chr1:g.200A>T", "chr1:g.300A>T")

  out <- biohttp::body_or_null(myvariant_variants(ids, chunk_size = 2))

  expect_identical(
    seen$calls,
    list(
      c("chr1:g.100_101insT", "chr1:g.100_101dup"),
      c("chr1:g.200A>T", "chr1:g.300A>T")
    )
  )
  expect_identical(out$id, ids)
  expect_identical(out$status, c("ok", "ok", "ok"))
})

test_that("a request with no insertion asks for the default fields only", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json("[]")
  })

  myvariant_variants("chr17:g.7676154G>C")

  expect_false(grepl("clinvar.alt", utils::URLdecode(url), fixed = TRUE))
})

# --- The client half ---------------------------------------------------------

test_that("no ids is no_data and never reaches the network", {
  reset_transport()
  expect_identical(myvariant_variants(character())$status, "no_data")
  expect_identical(myvariant_variants(NULL)$status, "no_data")
})
