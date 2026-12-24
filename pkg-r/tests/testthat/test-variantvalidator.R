# --- The recorded fixture ---------------------------------------------------

test_that("the recorded VariantValidator fixture parses as expected", {
  body <- read_fixture("variantvalidator_tp53.json")
  out <- variantvalidator_parse(body, "NM_000546.6:c.215C>G")

  expect_s3_class(out, "tbl_df")
  expect_true(out$resolved)
  expect_identical(out$gene, "TP53")
  expect_type(out$warnings, "list")
})

# --- The response is keyed by the answer -------------------------------------

test_that("the record is found by excluding the fixed keys", {
  # VariantValidator keys the object by the normalized variant, which is not
  # known before the call. flag and metadata are the only fixed keys. A parser
  # expecting a fixed name finds nothing.
  body <- list(
    flag = "gene_variant",
    metadata = list(version = "2.2"),
    `NM_000546.6:c.215C>G` = list(gene_symbol = "TP53")
  )
  out <- variantvalidator_parse(body, "submitted")

  expect_identical(out$normalized, "NM_000546.6:c.215C>G")
  expect_identical(out$gene, "TP53")
  expect_identical(out$submitted, "submitted")
})

test_that("a response with only the fixed keys parses to NULL", {
  expect_null(variantvalidator_parse(list(flag = "warning", metadata = list())))
  expect_null(variantvalidator_parse(list()))
})

# --- Warnings are the rejection reasons --------------------------------------

test_that("validation warnings are kept, not collapsed to a pass or fail", {
  # They are VariantValidator's rejection reasons, and a bare FALSE throws away
  # the only thing that tells a user what to fix.
  body <- list(
    flag = "warning",
    `NM_1:c.1A>T` = list(
      gene_symbol = "X",
      validation_warnings = list("position does not agree", "using RefSeq")
    )
  )
  out <- variantvalidator_parse(body, "NM_1:c.1A>T")

  expect_length(out$warnings[[1]], 2)
  expect_match(out$warnings[[1]][1], "position does not agree")
})

test_that("no warnings is an empty vector, not NULL", {
  body <- list(flag = "ok", `NM_1:c.1A>T` = list(gene_symbol = "X"))
  expect_identical(variantvalidator_parse(body)$warnings[[1]], character())
})

# --- The GRCh38 locus --------------------------------------------------------

test_that("the GRCh38 VCF locus is pulled out", {
  body <- list(
    flag = "ok",
    `NM_1:c.1A>T` = list(
      gene_symbol = "X",
      primary_assembly_loci = list(
        grch38 = list(
          vcf = list(
            chr = "chr17",
            pos = "7676154",
            ref = "G",
            alt = "C"
          )
        )
      )
    )
  )
  out <- variantvalidator_parse(body)

  expect_identical(out$chrom, "17")
  expect_identical(out$pos, 7676154L)
  expect_identical(out$ref, "G")
  expect_identical(out$alt, "C")
})

test_that("a body that names no build is read as GRCh38", {
  body <- list(
    flag = "ok",
    `NM_1:c.1A>T` = list(
      primary_assembly_loci = list(
        grch37 = list(vcf = list(chr = "17", pos = "1", ref = "A", alt = "T")),
        grch38 = list(vcf = list(chr = "17", pos = "2", ref = "A", alt = "T"))
      )
    )
  )
  out <- variantvalidator_parse(body)

  expect_identical(out$pos, 2L)
  expect_identical(out$assembly, "GRCh38")
})

# --- The locus follows the build ---------------------------------------------

test_that("a GRCh37 answer gives the GRCh37 locus and names the build", {
  # The response to variantvalidator_normalize("NM_000546.6:c.215C>G",
  # build = "GRCh37"). It holds the locus on both builds.
  body <- read_fixture("variantvalidator_tp53_grch37.json")
  out <- variantvalidator_parse(body, "NM_000546.6:c.215C>G")

  expect_identical(out$assembly, "GRCh37")
  expect_identical(out$chrom, "17")
  expect_identical(out$pos, 7579472L)
  expect_identical(out$ref, "G")
  expect_identical(out$alt, "C")
})

test_that("a GRCh38 answer gives the GRCh38 locus", {
  body <- read_fixture("variantvalidator_tp53.json")
  out <- variantvalidator_parse(body, "NM_000546.6:c.215C>G")

  expect_identical(out$assembly, "GRCh38")
  expect_identical(out$pos, 7676154L)
})

test_that("a build VariantValidator does not know is read as GRCh38", {
  # VariantValidator echoes the build it was sent, falls back to GRCh38 and
  # says so in a warning.
  body <- read_fixture("variantvalidator_tp53.json")
  body[["NM_000546.6:c.215C>G"]]$selected_assembly <- "GRCh99"
  out <- variantvalidator_parse(body, "NM_000546.6:c.215C>G")

  expect_identical(out$assembly, "GRCh38")
  expect_identical(out$pos, 7676154L)
})

test_that("the assembly column is the last one", {
  # The columns in front of it are at fixed positions.
  columns <- c(
    "resolved",
    "submitted",
    "normalized",
    "gene",
    "protein",
    "chrom",
    "pos",
    "ref",
    "alt",
    "warnings",
    "assembly"
  )
  resolved <- read_fixture("variantvalidator_tp53_grch37.json")
  rejected <- read_fixture("variantvalidator_tp53_ref_mismatch.json")

  expect_named(variantvalidator_parse(resolved), columns)
  expect_named(variantvalidator_parse(rejected), columns)
})

test_that("a rejected variant has no locus and no assembly", {
  body <- read_fixture("variantvalidator_tp53_ref_mismatch.json")
  out <- variantvalidator_parse(body, "NM_000546.6:c.215A>G")

  expect_true(is.na(out$pos))
  expect_identical(out$assembly, NA_character_)
})

# --- A genomic description ---------------------------------------------------

test_that("a genomic variant in several genes gives one row per gene", {
  # The response to NC_000002.12:g.233772413T>G, cut to three of its nine
  # records. The UGT1A genes share this exon, and each has its own MANE Select
  # transcript.
  body <- read_fixture("variantvalidator_genomic_ugt1a.json")
  out <- variantvalidator_parse(body, "NC_000002.12:g.233772413T>G")

  expect_identical(nrow(out), 3L)
  expect_identical(out$gene, c("UGT1A1", "UGT1A6", "UGT1A4"))
  expect_identical(
    out$normalized,
    c("NM_000463.3:c.1456T>G", "NM_001072.4:c.1453T>G", "NM_007120.3:c.1459T>G")
  )
  expect_identical(out$submitted, rep("NC_000002.12:g.233772413T>G", 3))
  expect_identical(out$pos, rep(233772413L, 3))
  expect_true(all(out$resolved))
})

test_that("an intergenic variant is normalized to its genomic description", {
  # The response to NC_000013.11:g.55000000G>A. VariantValidator keys the
  # record intergenic_variant_1, which is not a variant.
  body <- read_fixture("variantvalidator_intergenic.json")
  out <- variantvalidator_parse(body, "NC_000013.11:g.55000000G>A")

  expect_true(out$resolved)
  expect_identical(out$normalized, "NC_000013.11:g.55000000G>A")
  expect_identical(out$chrom, "13")
  expect_identical(out$pos, 55000000L)
  expect_identical(out$assembly, "GRCh38")
})

test_that("a variant outside the MANE Select transcript has a gene and a warning", {
  # The response to NC_000009.12:g.21994300A>T. The position is in a MANE Plus
  # Clinical transcript of CDKN2A, and the MANE Select transcript does not
  # cover it.
  body <- read_fixture("variantvalidator_cdkn2a_plus_clinical.json")
  out <- variantvalidator_parse(body, "NC_000009.12:g.21994300A>T")

  expect_identical(nrow(out), 1L)
  expect_true(out$resolved)
  expect_identical(out$gene, "CDKN2A")
  expect_identical(out$protein, "")
  expect_identical(out$normalized, "NC_000009.12:g.21994300A>T")
  expect_match(out$warnings[[1]][1], "mane_select", fixed = TRUE)
})

test_that("a genomic description asks for the MANE Select transcript", {
  # VariantValidator answers 404 when all transcripts are asked for a
  # description that is not on a transcript or a protein.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, utils::URLdecode(req$url))
    mock_json('{"flag":"warning","metadata":{}}')
  })

  variantvalidator_normalize("NC_000017.11:g.7676154G>C")
  variantvalidator_normalize("NC_012920.1:m.3243A>G")
  variantvalidator_normalize("17-7676154-G-C")

  expect_match(urls[1], "/NC_000017.11:g.7676154G>C/mane_select?", fixed = TRUE)
  expect_match(urls[2], "/NC_012920.1:m.3243A>G/mane_select?", fixed = TRUE)
  expect_match(urls[3], "/17-7676154-G-C/mane_select?", fixed = TRUE)
})

test_that("a transcript or protein description asks for all transcripts", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, utils::URLdecode(req$url))
    mock_json('{"flag":"warning","metadata":{}}')
  })

  variantvalidator_normalize("NM_000546.6:c.215C>G")
  variantvalidator_normalize("NR_002819.5:n.956T>A")
  variantvalidator_normalize("NP_000537.3:p.(Pro72Arg)")

  expect_match(urls[1], "/NM_000546.6:c.215C>G/all?", fixed = TRUE)
  expect_match(urls[2], "/NR_002819.5:n.956T>A/all?", fixed = TRUE)
  expect_match(urls[3], "/NP_000537.3:p.(Pro72Arg)/all?", fixed = TRUE)
})

test_that("the build is sent in the path and the answer is on that build", {
  reset_transport()
  url <- NULL
  body <- read_fixture_text("variantvalidator_tp53_grch37.json")
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json(body)
  })

  res <- variantvalidator_normalize("NM_000546.6:c.215C>G", build = "GRCh37")

  expect_match(url, "/variantvalidator/GRCh37/", fixed = TRUE)
  expect_identical(res$status, "ok")
  expect_identical(res$data$assembly, "GRCh37")
  expect_identical(res$data$pos, 7579472L)
})

# --- The client half ---------------------------------------------------------

test_that("the documented rate limit is the default", {
  expect_identical(VARIANTVALIDATOR_THROTTLE$capacity, 4)
  expect_identical(VARIANTVALIDATOR_THROTTLE$fill_time_s, 1)
})

test_that("a blank HGVS is no_data and never reaches the network", {
  reset_transport()
  expect_identical(variantvalidator_normalize("")$status, "no_data")
  expect_identical(variantvalidator_normalize(NULL)$status, "no_data")
})

# --- A rejected variant is not resolved --------------------------------------

test_that("a variant VariantValidator rejected is not reported as resolved", {
  # The response to variantvalidator_normalize("NM_000546.6:c.215A>G"). The
  # reference base is wrong, so VariantValidator answers flag "warning" and
  # keys the record validation_warning_1. That key is not a variant.
  body <- read_fixture("variantvalidator_tp53_ref_mismatch.json")
  out <- variantvalidator_parse(body, "NM_000546.6:c.215A>G")

  expect_false(out$resolved)
  expect_true(is.na(out$normalized))
  expect_identical(out$submitted, "NM_000546.6:c.215A>G")
  expect_match(out$warnings[[1]][1], "ReferenceMismatchError")
})

test_that("an error flag or a validation_warning key also means not resolved", {
  error_flag <- list(flag = "error", `NM_1:c.1A>T` = list(gene_symbol = "X"))
  warning_key <- list(flag = "gene_variant", validation_warning_1 = list())

  expect_false(variantvalidator_parse(error_flag)$resolved)
  expect_true(is.na(variantvalidator_parse(error_flag)$normalized))
  expect_false(variantvalidator_parse(warning_key)$resolved)
})

test_that("the recorded good variant is still resolved", {
  body <- read_fixture("variantvalidator_tp53.json")
  out <- variantvalidator_parse(body, "NM_000546.6:c.215C>G")

  expect_true(out$resolved)
  expect_identical(out$normalized, "NM_000546.6:c.215C>G")
})

# --- The HGVS string in the path ---------------------------------------------

test_that("the HGVS string is percent-encoded in the path", {
  # Sent as is, the ? in an uncertain range ends the path, so VariantValidator
  # gets a cut variant and the rest is read as a query string.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"flag":"warning","metadata":{}}')
  })

  hgvs <- "NM_004006.2:c.(?_-1)_(*1_?)del"
  variantvalidator_normalize(hgvs)

  # Brackets and * are legal in a path, and some httr2 and libcurl builds send
  # them as they are, so the test does not pin one encoding. What has to hold
  # is that no ? reaches the path raw and the path decodes to the input.
  path <- sub("^.*/GRCh38/(.*)/all\\?.*$", "\\1", url)
  expect_false(grepl("?", path, fixed = TRUE))
  expect_identical(utils::URLdecode(path), hgvs)
})

test_that("more than one HGVS string is refused before any request", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("{}")
  })

  expect_error(
    variantvalidator_normalize(c("NM_1:c.1A>T", "NM_2:c.2C>G")),
    "`hgvs` expects one value"
  )
  expect_identical(calls, 0L)
})
