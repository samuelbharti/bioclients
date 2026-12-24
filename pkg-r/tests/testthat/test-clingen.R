# --- The recorded fixture ---------------------------------------------------

test_that("the recorded Allele Registry fixture parses as expected", {
  body <- read_fixture("clingen_alleles_batch.json")
  out <- clingen_parse_batch(body)

  expect_s3_class(out, "tbl_df")
  expect_true(out$resolved[1])
  expect_identical(out$caid[1], "CA000072")
  expect_identical(out$clinvar_allele_id[1], 27390L)
  expect_match(out$title[1], "TP53")
})

# --- An unresolved input keeps its row ---------------------------------------

test_that("an input ClinGen could not resolve becomes a row with a reason", {
  # ClinGen answers with an object carrying no @id and an errorType instead.
  # Dropping it would shift every later row onto the wrong variant and lose the
  # reason the input was rejected.
  out <- clingen_parse_allele(list(
    errorType = "IncorrectHgvsPosition",
    message = "position does not match reference"
  ))

  expect_false(out$resolved)
  expect_identical(out$reason, "position does not match reference")
  expect_true(is.na(out$caid))
})

test_that("errorType is used when there is no message", {
  out <- clingen_parse_allele(list(errorType = "NoConsistentAlignment"))
  expect_identical(out$reason, "NoConsistentAlignment")
})

test_that("resolved and unresolved rows sit in one table", {
  body <- list(
    list(`@id` = "http://reg.genome.network/allele/CA000072"),
    list(errorType = "IncorrectHgvsPosition")
  )
  out <- clingen_parse_batch(body)

  expect_identical(nrow(out), 2L)
  expect_identical(out$resolved, c(TRUE, FALSE))
})

# --- The GRCh38 locus --------------------------------------------------------

test_that("only a chromosomal GRCh38 allele is read as the locus", {
  # Without the NC_ check this could pick up a scaffold or an older build and
  # report coordinates that do not mean what the caller assumes.
  element <- list(
    `@id` = "http://x/allele/CA1",
    genomicAlleles = list(
      list(
        referenceGenome = "GRCh37",
        chromosome = "17",
        hgvs = list("NC_000017.10:g.1A>T"),
        coordinates = list(list(start = 1, referenceAllele = "A", allele = "T"))
      ),
      list(
        referenceGenome = "GRCh38",
        chromosome = "17",
        hgvs = list("NC_000017.11:g.7676154G>C"),
        # Interbase, the way ClinGen sends it: the G at 7676154 is 7676153 to
        # 7676154.
        coordinates = list(list(
          start = 7676153,
          end = 7676154,
          referenceAllele = "G",
          allele = "C"
        ))
      )
    )
  )
  out <- clingen_parse_allele(element)

  expect_identical(out$chrom, "17")
  expect_identical(out$pos, 7676154L)
  expect_identical(out$ref, "G")
})

test_that("pos on the recorded fixture is the 1-based position", {
  # ClinGen's coordinates are interbase (0-based). The fixture's first allele is
  # NC_000017.11:g.7676154G>C, which ClinGen sends as start 7676153.
  body <- read_fixture("clingen_alleles_batch.json")
  out <- clingen_parse_batch(body)

  expect_identical(out$pos, c(7676154L, 140753336L))
  expect_identical(out$ref, c("G", "A"))
  expect_identical(out$alt, c("C", "T"))
})

# The coordinate shapes below are the ones the Allele Registry returns for
# NC_000013.11:g.32340301del and NC_000017.11:g.7676154_7676155insT.
clingen_indel <- function(start, end, ref, alt) {
  list(
    `@id` = "http://x/allele/CA1",
    genomicAlleles = list(list(
      referenceGenome = "GRCh38",
      chromosome = "13",
      hgvs = list("NC_000013.11:g.1del"),
      coordinates = list(list(
        start = start,
        end = end,
        referenceAllele = ref,
        allele = alt
      ))
    ))
  )
}

test_that("an indel's pos is the VCF anchor position, the base before it", {
  # ClinGen sends the deleted T at 32340301 as start 32340300 with an empty
  # allele. VCF puts a deletion at the base before it, which is 32340300.
  deletion <- clingen_parse_allele(clingen_indel(32340300, 32340301, "T", ""))
  expect_identical(deletion$pos, 32340300L)
  expect_identical(deletion$ref, "T")
  expect_identical(deletion$alt, "")

  # An insertion between 7676154 and 7676155 is start = end = 7676154. VCF puts
  # it at 7676154, the base before it.
  insertion <- clingen_parse_allele(clingen_indel(7676154, 7676154, "", "T"))
  expect_identical(insertion$pos, 7676154L)
})

# --- The VCF locus of an indel ------------------------------------------------

# clingen_alleles_indels.json holds NM_000492.4:c.1521_1523del (CFTR F508del),
# NM_007294.4:c.5266dup (BRCA1), NM_004333.6:c.1798_1799delinsAA (BRAF V600K)
# and NM_000314.8:c.800del (PTEN), in that order.

test_that("an indel in a repeat gets the VCF locus of its gnomAD record", {
  # ClinGen shifts an indel to the right end of a repeat. F508del comes as
  # start 117559591 with CTT deleted, and gnomAD writes it 7-117559590-ATCT-A.
  # The BRCA1 duplication comes as an insertion of G at 43057065, and gnomAD
  # writes it 17-43057062-T-TG.
  out <- clingen_parse_batch(read_fixture("clingen_alleles_indels.json"))

  expect_identical(out$chrom[1:2], c("7", "17"))
  expect_identical(out$pos[1:2], c(117559590L, 43057062L))
  expect_identical(out$ref[1:2], c("ATCT", "T"))
  expect_identical(out$alt[1:2], c("A", "TG"))
})

test_that("an allele with no gnomAD record gets ClinGen's own locus", {
  # ClinGen lists no gnomAD record for the BRAF V600K delins.
  out <- clingen_parse_batch(read_fixture("clingen_alleles_indels.json"))

  expect_identical(out$chrom[3], "7")
  expect_identical(out$pos[3], 140753336L)
  expect_identical(out$ref[3], "AC")
  expect_identical(out$alt[3], "TT")
})

test_that("gnomAD_3 is read when there is no gnomAD_4 record", {
  body <- read_fixture("clingen_alleles_indels.json")
  body[[1]]$externalRecords$gnomAD_4 <- NULL
  out <- clingen_parse_allele(body[[1]])

  expect_identical(out$pos, 117559590L)
  expect_identical(out$ref, "ATCT")
})

test_that("a gnomAD_2 record is not read, because it is on GRCh37", {
  body <- read_fixture("clingen_alleles_indels.json")
  body[[1]]$externalRecords$gnomAD_4 <- NULL
  body[[1]]$externalRecords$gnomAD_3 <- NULL
  out <- clingen_parse_allele(body[[1]])

  # ClinGen's own GRCh38 locus: the base before the deleted CTT.
  expect_identical(out$pos, 117559591L)
  expect_identical(out$ref, "CTT")
  expect_identical(out$alt, "")
})

test_that("a gnomAD id that is not chrom-pos-ref-alt is passed over", {
  body <- read_fixture("clingen_alleles_indels.json")
  body[[1]]$externalRecords$gnomAD_4[[1]]$id <- "7-117559590"
  body[[1]]$externalRecords$gnomAD_3 <- NULL
  out <- clingen_parse_allele(body[[1]])

  expect_identical(out$pos, 117559591L)
  expect_identical(out$ref, "CTT")
})

# --- The MyVariant id ---------------------------------------------------------

test_that("the MyVariant id is built from the gnomAD locus", {
  # The gnomAD ids are 7-117559590-ATCT-A, 17-43057062-T-TG and
  # 10-87958012-TA-T. MyVariant keeps its gnomAD and ClinVar data under the id
  # of the left-aligned record.
  out <- clingen_parse_batch(read_fixture("clingen_alleles_indels.json"))

  expect_identical(
    out$myvariant_hg38[c(1, 2, 4)],
    c(
      "chr7:g.117559591_117559593del",
      "chr17:g.43057062_43057063insG",
      "chr10:g.87958013del"
    )
  )
})

test_that("a built id ClinGen does not list is added after the listed ones", {
  # For NM_000314.8:c.800del ClinGen lists only chr10:g.87958018del, the right
  # end of a repeat. MyVariant keeps the ClinVar data under chr10:g.87958013del.
  out <- clingen_parse_batch(read_fixture("clingen_alleles_indels.json"))

  expect_identical(
    out$myvariant_hg38_all[4],
    "chr10:g.87958018del;chr10:g.87958013del"
  )
  # ClinGen lists the built id for the other two, so nothing is added.
  expect_identical(
    out$myvariant_hg38_all[1:2],
    c(
      "chr7:g.117559592_117559594del;chr7:g.117559591_117559593del",
      "chr17:g.43057065dupG;chr17:g.43057062_43057063insG"
    )
  )
})

test_that("with no gnomAD locus the listed id with the lowest start is used", {
  # ClinGen lists chr7:g.117559592_117559594del first for F508del, and the
  # left-aligned chr7:g.117559591_117559593del second.
  body <- read_fixture("clingen_alleles_indels.json")
  body[[1]]$externalRecords$gnomAD_4 <- NULL
  body[[1]]$externalRecords$gnomAD_3 <- NULL
  body[[4]]$externalRecords$gnomAD_4 <- NULL
  out <- clingen_parse_batch(body)

  expect_identical(out$myvariant_hg38[1], "chr7:g.117559591_117559593del")
  expect_identical(
    out$myvariant_hg38_all[1],
    "chr7:g.117559592_117559594del;chr7:g.117559591_117559593del"
  )
  # A single listed id is returned as it is.
  expect_identical(out$myvariant_hg38[4], "chr10:g.87958018del")
  expect_identical(out$myvariant_hg38_all[4], "chr10:g.87958018del")
})

test_that("the id of an SNV is the one ClinGen lists", {
  out <- clingen_parse_batch(read_fixture("clingen_alleles_batch.json"))

  expect_identical(
    out$myvariant_hg38,
    c("chr17:g.7676154G>C", "chr7:g.140753336A>T")
  )
  expect_identical(out$myvariant_hg38_all, out$myvariant_hg38)
})

test_that("the column of every MyVariant id is the last one", {
  # The columns in front of it are at fixed positions, for a resolved row and
  # for an unresolved one.
  columns <- c(
    "resolved",
    "caid",
    "reason",
    "rsid",
    "clinvar_allele_id",
    "clinvar_variation_id",
    "myvariant_hg38",
    "chrom",
    "pos",
    "ref",
    "alt",
    "title",
    "myvariant_hg38_all"
  )
  resolved <- clingen_parse_batch(read_fixture("clingen_alleles_indels.json"))
  unresolved <- clingen_parse_allele(list(errorType = "NoConsistentAlignment"))

  expect_named(resolved, columns)
  expect_named(unresolved, columns)
})

test_that("the client puts the input first and every MyVariant id last", {
  reset_transport()
  body <- read_fixture_text("clingen_alleles_indels.json")
  httr2::local_mocked_responses(function(req) mock_json(body))

  res <- clingen_alleles(c(
    "NM_1:c.1del",
    NA,
    "NM_3:c.3dup",
    "x",
    "NM_5:c.5del"
  ))
  out <- biohttp::body_or_null(res)

  expect_identical(
    names(out)[1:8],
    c(
      "hgvs",
      "resolved",
      "caid",
      "reason",
      "rsid",
      "clinvar_allele_id",
      "clinvar_variation_id",
      "myvariant_hg38"
    )
  )
  expect_identical(
    names(out)[9:14],
    c(
      "chrom",
      "pos",
      "ref",
      "alt",
      "title",
      "myvariant_hg38_all"
    )
  )
  expect_identical(out$myvariant_hg38_all[2], NA_character_)
  expect_identical(
    out$myvariant_hg38_all[5],
    "chr10:g.87958018del;chr10:g.87958013del"
  )
})

test_that("an allele with no gnomAD record and no listed id has NA", {
  # ClinGen lists neither for the BRAF V600K delins.
  out <- clingen_parse_batch(read_fixture("clingen_alleles_indels.json"))

  expect_identical(out$myvariant_hg38[3], NA_character_)
  expect_identical(out$myvariant_hg38_all[3], NA_character_)
})

test_that("a non-chromosomal GRCh38 allele is not used", {
  element <- list(
    `@id` = "http://x/allele/CA1",
    genomicAlleles = list(list(
      referenceGenome = "GRCh38",
      chromosome = "17",
      hgvs = list("NW_012345.1:g.1A>T"),
      coordinates = list(list(start = 1, referenceAllele = "A", allele = "T"))
    ))
  )
  expect_true(is.na(clingen_parse_allele(element)$pos))
})

# --- The client half ---------------------------------------------------------

test_that("the batch POST needs no key and sends newline-delimited text", {
  reset_transport()
  sent <- NULL
  url <- NULL
  headers <- NULL
  httr2::local_mocked_responses(function(req) {
    body <- req$body$data
    sent <<- if (is.raw(body)) rawToChar(body) else as.character(body)
    url <<- req$url
    headers <<- names(req$headers)
    mock_json('[{"@id":"http://x/allele/CA1"}]')
  })

  clingen_alleles(c("NM_1:c.1A>T", "NM_2:c.2C>G"))

  expect_identical(sent, "NM_1:c.1A>T\nNM_2:c.2C>G")
  expect_match(url, "file=hgvs", fixed = TRUE)
  # No credential of any kind goes out.
  expect_false(any(grepl("Authorization", headers, fixed = TRUE)))
  expect_false(any(grepl("api", tolower(headers), fixed = TRUE)))
})

test_that("the request still goes through biohttp's transport", {
  # This client builds its own request because biohttp has no text/plain POST
  # wrapper. It still has to perform through biohttp, or it loses the retries,
  # the breaker, and the envelope. With the breaker open, a request that goes
  # through biohttp is skipped.
  reset_transport()
  for (i in seq_len(5)) {
    biohttp::breaker_record("reg.clinicalgenome.org", reachable = FALSE)
  }
  # No mock installed, so a dispatched request would hit the network.
  res <- clingen_alleles("NM_1:c.1A>T")

  expect_identical(res$status, "skipped")
  reset_transport()
})

test_that("no HGVS is no_data and never reaches the network", {
  reset_transport()
  expect_identical(clingen_alleles(character())$status, "no_data")
  expect_identical(clingen_alleles(c(NA, ""))$status, "no_data")
})

# --- One row per input -------------------------------------------------------

test_that("a blank input keeps its row, so later rows stay aligned", {
  # Dropping the NA and the "" would give 2 rows for 4 inputs and put the last
  # answer on the second input.
  reset_transport()
  sent <- NULL
  httr2::local_mocked_responses(function(req) {
    body <- req$body$data
    sent <<- if (is.raw(body)) rawToChar(body) else as.character(body)
    mock_json(paste0(
      '[{"@id":"http://x/allele/CA1"},',
      '{"@id":"http://x/allele/CA4"}]'
    ))
  })

  res <- clingen_alleles(c("NM_1:c.1A>T", NA, "", "NM_4:c.4C>G"))
  out <- biohttp::body_or_null(res)

  # Only the usable inputs are sent.
  expect_identical(sent, "NM_1:c.1A>T\nNM_4:c.4C>G")
  expect_identical(nrow(out), 4L)
  expect_identical(out$hgvs, c("NM_1:c.1A>T", NA, "", "NM_4:c.4C>G"))
  expect_identical(out$caid, c("CA1", NA, NA, "CA4"))
  expect_identical(out$resolved, c(TRUE, FALSE, FALSE, TRUE))
})

test_that("a record count that does not match the inputs is an error", {
  # ClinGen answers in input order. If the counts differ, no row can be matched
  # to its input, so no table is returned.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('[{"@id":"http://x/allele/CA1"}]')
  })

  res <- clingen_alleles(c("NM_1:c.1A>T", "NM_2:c.2C>G"))

  expect_identical(res$status, "error")
  expect_null(res$data)
})

test_that("an unregistered allele has its locus but no CA id", {
  # ClinGen answers an allele nobody registered with the blank node "_:CA".
  # Reported as is, the caid column would hold "_:CA", which is not an id.
  element <- list(
    `@id` = "_:CA",
    communityStandardTitle = list("NM_015378.4(VPS13D):c.9021+169C>G"),
    genomicAlleles = list(list(
      chromosome = "1",
      referenceGenome = "GRCh38",
      hgvs = list("NC_000001.11:g.12345678C>G"),
      coordinates = list(list(
        allele = "G",
        referenceAllele = "C",
        start = 12345677,
        end = 12345678
      ))
    ))
  )

  out <- clingen_parse_allele(element)

  expect_true(out$resolved)
  expect_identical(out$caid, NA_character_)
  expect_match(out$reason, "not registered")
  expect_identical(out$pos, 12345678L)
  expect_identical(out$ref, "C")
})
