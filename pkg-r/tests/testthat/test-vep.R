# --- Recorded fixture --------------------------------------------------------

test_that("the recorded VEP fixture parses as expected", {
  body <- read_fixture("vep_region.json")
  keys <- vapply(body, vep_element_key, character(1))
  out <- vep_parse_batch(body, keys)

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), length(keys))
  expect_true(any(!is.na(out$consequence)))
})

# --- Trap: AlphaMissense is nested -------------------------------------------

test_that("AlphaMissense is read from inside the transcript", {
  # It lives at transcript_consequences[].alphamissense, never at the top level.
  # A read from the top level finds nothing, which looks as if VEP does not
  # serve AlphaMissense.
  element <- list(
    most_severe_consequence = "missense_variant",
    transcript_consequences = list(list(
      gene_symbol = "BRAF",
      consequence_terms = list("missense_variant"),
      alphamissense = list(am_pathogenicity = 0.99, am_class = "pathogenic")
    ))
  )
  out <- vep_parse_element(element)

  expect_equal(out$alphamissense, 0.99)
  expect_identical(out$alphamissense_class, "pathogenic")
})

test_that("a top-level AlphaMissense is not where it is looked for", {
  # The same numbers at the top level give NA, so the nesting matters.
  element <- list(
    most_severe_consequence = "missense_variant",
    alphamissense = list(am_pathogenicity = 0.99),
    transcript_consequences = list(list(
      consequence_terms = list("missense_variant")
    ))
  )
  expect_true(is.na(vep_parse_element(element)$alphamissense))
})

# --- Trap: the body has to be a JSON array -----------------------------------

test_that("variants serialises as an array, not an object", {
  # A named R list becomes a JSON object and VEP answers 500. unname() is
  # load-bearing.
  reset_transport()
  sent <- NULL
  httr2::local_mocked_responses(function(req) {
    sent <<- req$body$data
    mock_json("[]")
  })

  vep_variants(c("7", "17"), c(140753336, 7676154), c("A", "G"), c("T", "C"))

  expect_null(names(sent$variants))
  expect_type(sent$variants, "list")
  expect_length(sent$variants, 2)
})

# --- Trap: the batch cap of 200 ----------------------------------------------

test_that("more than 200 variants is refused, not truncated", {
  reset_transport()
  n <- VEP_BATCH + 1
  expect_error(
    vep_variants(rep("1", n), seq_len(n), rep("A", n), rep("T", n)),
    "at most 200"
  )
})

test_that("the cap matches the service limit", {
  expect_identical(VEP_BATCH, 200L)
})

# --- Trap: indels are renumbered ---------------------------------------------

test_that("every input row of the recorded indel batch comes back populated", {
  # A VEP reply for AlphaMissense=1&mane=1&numbers=1&vcf_string=1 on one SNV,
  # one insertion, one deletion and one delins at public sites: TP53
  # p.Pro72Arg, a PCSK9 intronic insertion, CFTR p.Phe508del and a TP53 exonic
  # delins. VEP renumbers three of the four, so a key rebuilt from the
  # reported coordinates matches only the SNV.
  body <- read_fixture("vep_region_indels.json")
  keys <- c(
    vep_key("17", 7676154, "G", "C"),
    vep_key("1", 55516888, "T", "TA"),
    vep_key("7", 117559590, "ATCT", "A"),
    vep_key("17", 7675088, "CGC", "TA")
  )
  out <- vep_parse_batch(body, keys)

  expect_identical(nrow(out), 4L)
  expect_identical(out$key, keys)
  expect_false(anyNA(out$consequence))
  expect_identical(
    out$consequence,
    c(
      "missense_variant",
      "intron_variant",
      "inframe_deletion",
      "frameshift_variant"
    )
  )
  expect_identical(out$gene[c(1, 3, 4)], c("TP53", "CFTR", "TP53"))
})

test_that("the key VEP rebuilds for an indel is not the key that was asked", {
  # This is the trap. The insertion sent as 1 55516888 T>TA is reported with
  # start 55516889 and allele_string -/A.
  body <- read_fixture("vep_region_indels.json")
  insertion <- body[[2]]

  expect_identical(insertion$start, 55516889L)
  expect_identical(insertion$allele_string, "-/A")
  expect_false(
    identical(vep_element_key(insertion), vep_key("1", 55516888, "T", "TA"))
  )
})

test_that("the echoed input is matched before the vcf_string", {
  # VEP re-anchors a delins in vcf_string: CGC>TA at 7675088 is reported as
  # 17-7675087-GCGC-GTA. Only the echoed input carries the key that was asked.
  element <- list(
    input = "17 7675088 . CGC TA . . .",
    vcf_string = "17-7675087-GCGC-GTA",
    seq_region_name = "17",
    start = 7675088,
    allele_string = "CGC/TA",
    most_severe_consequence = "frameshift_variant",
    transcript_consequences = list(list(
      gene_symbol = "TP53",
      consequence_terms = list("frameshift_variant")
    ))
  )
  out <- vep_parse_batch(list(element), vep_key("17", 7675088, "CGC", "TA"))

  expect_identical(out$gene, "TP53")
  expect_identical(
    vep_element_keys(element)[1],
    vep_key("17", 7675088, "CGC", "TA")
  )
})

test_that("an element without an input line still matches on vcf_string", {
  element <- list(
    vcf_string = "1-55516888-T-TA",
    seq_region_name = "1",
    start = 55516889,
    allele_string = "-/A",
    most_severe_consequence = "intron_variant",
    transcript_consequences = list()
  )
  out <- vep_parse_batch(list(element), vep_key("1", 55516888, "T", "TA"))

  expect_identical(out$consequence, "intron_variant")
})

test_that("vcf_string is requested so the second identity is present", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json("[]")
  })

  vep_variants("7", 140753336, "A", "T")

  expect_match(url, "vcf_string=1", fixed = TRUE)
})

# --- Request options ---------------------------------------------------------

test_that("the default options are the four flags the parsers rely on", {
  expect_identical(
    vep_default_options(),
    list(AlphaMissense = 1, mane = 1, numbers = 1, vcf_string = 1)
  )
})

test_that("options become a query string, with off flags omitted", {
  options <- c(
    vep_default_options(),
    list(CADD = TRUE, REVEL = FALSE, af = 0, hgvs = NULL, SpliceAI = 1)
  )
  expect_identical(
    vep_query_string(options),
    "AlphaMissense=1&mane=1&numbers=1&vcf_string=1&CADD=1&SpliceAI=1"
  )
  expect_identical(vep_query_string(list()), "")
  expect_identical(vep_query_string(NULL), "")
})

test_that("a valued option is carried through and encoded", {
  expect_identical(
    vep_query_string(list(pick_order = "mane_select,canonical")),
    "pick_order=mane_select%2Ccanonical"
  )
})

test_that("dbNSFP is refused", {
  # See the file header. dbNSFP values come back in dbNSFP's own transcript
  # order, not aligned to the transcript VEP reports, so they would describe a
  # different transcript than the rest of the row.
  expect_error(vep_query_string(list(dbNSFP = "REVEL_score")), "dbNSFP")
  reset_transport()
  expect_error(
    vep_variants("7", 140753336, "A", "T", options = list(dbNSFP = "x")),
    "dbNSFP"
  )
})

test_that("unnamed options are refused, not sent as garbage", {
  expect_error(vep_query_string(list(1, 2)), "named")
})

test_that("vep_variants sends the options on the query string", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json("[]")
  })

  vep_variants(
    "7",
    140753336,
    "A",
    "T",
    options = c(vep_default_options(), list(af_gnomadg = 1, CADD = 1))
  )

  expect_match(url, "AlphaMissense=1", fixed = TRUE)
  expect_match(url, "af_gnomadg=1", fixed = TRUE)
  expect_match(url, "CADD=1", fixed = TRUE)
})

test_that("the default request asks for exactly the default flags", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json("[]")
  })

  vep_variants("7", 140753336, "A", "T")

  expect_identical(
    sub("^.*\\?", "", url),
    "AlphaMissense=1&mane=1&numbers=1&vcf_string=1"
  )
})

# --- The transcript columns the optional flags add ---------------------------

test_that("the recorded frequency batch fills the predictor columns", {
  # A VEP reply with the defaults plus af_gnomadg=1&af_gnomade=1&CADD=1&
  # SpliceAI=1&REVEL=1&hgvs=1 for the same four sites as vep_region_indels.
  body <- read_fixture("vep_region_indels_freq.json")
  keys <- c(
    vep_key("17", 7676154, "G", "C"),
    vep_key("1", 55516888, "T", "TA"),
    vep_key("7", 117559590, "ATCT", "A"),
    vep_key("17", 7675088, "CGC", "TA")
  )
  out <- vep_parse_batch(body, keys)

  expect_identical(out$key, keys)
  expect_identical(
    out$transcript,
    c(
      "ENST00000269305",
      "ENST00000643167",
      "ENST00000003084",
      "ENST00000269305"
    )
  )
  expect_identical(out$gene_id[1], "ENSG00000141510")
  expect_identical(out$biotype[2], "lncRNA")
  expect_identical(out$hgvsc[1], "ENST00000269305.9:c.215C>G")
  expect_identical(out$hgvsp[1], "ENSP00000269305.4:p.Pro72Arg")
  expect_identical(out$hgvsp[3], "ENSP00000003084.6:p.Phe508del")
  expect_identical(out$hgvsp[4], "ENSP00000269305.4:p.Arg174SerfsTer73")
  expect_identical(out$codons[1], "cCc/cGc")
  expect_identical(out$amino_acids[1], "P/R")
  expect_equal(out$cadd_phred[1], 12.91)
  expect_equal(out$cadd_raw[1], 1.299883)
  expect_equal(out$revel[1], 0.368)
  expect_equal(out$cadd_phred[3], 17.55)
  # SpliceAI reports four delta scores per transcript. All zero here, which is
  # an answer, not an absence.
  expect_equal(out$spliceai_ds_ag[1], 0)
  expect_equal(out$spliceai_max[1], 0)
  expect_true(is.na(out$spliceai_max[2]))
  # An intronic lncRNA insertion has no protein annotation and no scores.
  expect_true(is.na(out$hgvsp[2]))
  expect_true(is.na(out$cadd_phred[2]))
})

test_that("spliceai_max is the largest of the four delta scores", {
  element <- list(
    most_severe_consequence = "splice_region_variant",
    transcript_consequences = list(list(
      consequence_terms = list("splice_region_variant"),
      spliceai = list(DS_AG = 0.01, DS_AL = 0.62, DS_DG = 0, DS_DL = 0.2)
    ))
  )
  out <- vep_parse_element(element)

  expect_equal(out$spliceai_ds_al, 0.62)
  expect_equal(out$spliceai_max, 0.62)
})

test_that("canonical is TRUE on the marked transcript and NA elsewhere", {
  marked <- list(
    most_severe_consequence = "missense_variant",
    transcript_consequences = list(list(
      consequence_terms = list("missense_variant"),
      canonical = 1L
    ))
  )
  unmarked <- list(
    most_severe_consequence = "missense_variant",
    transcript_consequences = list(list(
      consequence_terms = list("missense_variant")
    ))
  )
  expect_true(vep_parse_element(marked)$canonical)
  expect_true(is.na(vep_parse_element(unmarked)$canonical))
})

test_that("the optional columns are NA when the flags were not asked", {
  body <- read_fixture("vep_region.json")
  out <- vep_parse_element(body[[1]])

  expect_identical(out$transcript, "ENST00000269305")
  expect_true(is.na(out$hgvsc))
  expect_true(is.na(out$cadd_phred))
  expect_true(is.na(out$revel))
  expect_true(is.na(out$spliceai_max))
  expect_true(is.na(out$lof))
})

test_that("the LOFTEE call is read into lof", {
  element <- list(
    most_severe_consequence = "stop_gained",
    transcript_consequences = list(list(
      consequence_terms = list("stop_gained"),
      lof = "HC"
    ))
  )
  expect_identical(vep_parse_element(element)$lof, "HC")
})

# --- Colocated variants ------------------------------------------------------

test_that("the recorded frequency batch fills the colocated columns", {
  body <- read_fixture("vep_region_indels_freq.json")
  keys <- c(
    vep_key("17", 7676154, "G", "C"),
    vep_key("1", 55516888, "T", "TA"),
    vep_key("7", 117559590, "ATCT", "A"),
    vep_key("17", 7675088, "CGC", "TA")
  )
  out <- vep_parse_batch(body, keys)

  expect_identical(out$rsid, c("rs1042522", NA, "rs113993960", NA))
  expect_equal(out$gnomadg_af[1], 0.6268)
  expect_equal(out$gnomade_af[1], 0.7163)
  # The largest per-population value, not the overall one.
  expect_equal(out$gnomadg_af_max[1], 0.745)
  expect_equal(out$gnomade_af_max[1], 0.7477)
  expect_gt(out$gnomadg_af_max[1], out$gnomadg_af[1])
  expect_equal(out$gnomadg_af[3], 0.007884)
  expect_identical(
    out$clin_sig[3],
    "risk_factor;pathogenic;drug_response;likely_pathogenic"
  )
  expect_true(all(is.na(out$gnomadg_af[c(2, 4)])))
})

test_that("clin_sig is the significance of the element's own allele", {
  # rs1042522 is multi-allelic. The C allele is what was asked, and VEP lists
  # the significance of every allele in clin_sig, so reading that would hand
  # the T allele's conflicting call to the C allele.
  body <- read_fixture("vep_region_indels_freq.json")
  out <- vep_parse_colocated(body[[1]])

  expect_identical(out$clin_sig, "pathogenic;benign")
  expect_false(grepl("conflicting", out$clin_sig, fixed = TRUE))
})

test_that("frequencies are read for the element's allele", {
  element <- list(
    allele_string = "G/T",
    colocated_variants = list(list(
      id = "rs1",
      frequencies = list(
        C = list(gnomadg = 0.6),
        T = list(gnomadg = 0.01, gnomadg_afr = 0.02)
      )
    ))
  )
  out <- vep_parse_colocated(element)

  expect_equal(out$gnomadg_af, 0.01)
  expect_equal(out$gnomadg_af_max, 0.02)
})

test_that("a deletion's frequencies are keyed by the dash allele", {
  body <- read_fixture("vep_region_indels_freq.json")
  deletion <- body[[3]]

  expect_identical(deletion$allele_string, "TCT/-")
  expect_identical(names(deletion$colocated_variants[[1]]$frequencies), "-")
  expect_equal(vep_parse_colocated(deletion)$gnomadg_af, 0.007884)
})

test_that("the dbSNP record is read, not the COSMIC or HGMD entry beside it", {
  body <- read_fixture("vep_region_indels_freq.json")
  ids <- vapply(body[[1]]$colocated_variants, function(co) co$id, character(1))

  expect_true(any(grepl("^COSV", ids)))
  expect_identical(vep_parse_colocated(body[[1]])$rsid, "rs1042522")
})

test_that("an element with only somatic entries has no rsid", {
  element <- list(
    allele_string = "G/C",
    colocated_variants = list(list(id = "COSV123", somatic = 1))
  )
  out <- vep_parse_colocated(element)

  expect_true(is.na(out$rsid))
  expect_true(is.na(out$gnomadg_af))
})

test_that("no colocated variants is a row of NA", {
  out <- vep_parse_colocated(list(allele_string = "G/C"))
  expect_identical(nrow(out), 1L)
  expect_true(all(is.na(out)))
})

test_that("clin_sig falls back to the union when there is no per-allele form", {
  element <- list(
    allele_string = "G/C",
    colocated_variants = list(list(
      id = "rs1",
      clin_sig = list("benign", "likely_benign")
    ))
  )
  expect_identical(
    vep_parse_colocated(element)$clin_sig,
    "benign;likely_benign"
  )
})

test_that("an allele missing from clin_sig_allele gets NA, not the union", {
  # Modelled on rs113488022: the site is A/C/G/T and clin_sig_allele lists
  # only T and C. The union in clin_sig belongs to those two alleles, so
  # handing it to G would give G a significance ClinVar never gave it.
  element <- list(
    allele_string = "A/G",
    colocated_variants = list(list(
      id = "rs1",
      clin_sig_allele = "T:pathogenic;C:likely_pathogenic",
      clin_sig = list("pathogenic", "likely_pathogenic")
    ))
  )
  expect_true(is.na(vep_parse_colocated(element)$clin_sig))
})

test_that("the batch row carries both halves and the empty row matches", {
  body <- read_fixture("vep_region_indels_freq.json")
  out <- vep_parse_batch(body, c(vep_key("17", 7676154, "G", "C"), "9-1-A-T"))

  expect_true(all(c("hgvsc", "rsid", "gnomadg_af") %in% names(out)))
  expect_identical(nrow(out), 2L)
  expect_true(is.na(out$rsid[2]))
})

# --- Trap: order is not promised ---------------------------------------------

test_that("results are matched by identity, not by array position", {
  # VEP does not promise response order. Zipping by index assigns consequences
  # to the wrong variants, silently.
  body <- list(
    list(
      seq_region_name = "17",
      start = 7676154,
      allele_string = "G/C",
      most_severe_consequence = "missense_variant",
      transcript_consequences = list(list(
        gene_symbol = "TP53",
        consequence_terms = list("missense_variant")
      ))
    ),
    list(
      seq_region_name = "7",
      start = 140753336,
      allele_string = "A/T",
      most_severe_consequence = "missense_variant",
      transcript_consequences = list(list(
        gene_symbol = "BRAF",
        consequence_terms = list("missense_variant")
      ))
    )
  )
  # Asked in the opposite order to the response.
  keys <- c(vep_key("7", 140753336, "A", "T"), vep_key("17", 7676154, "G", "C"))
  out <- vep_parse_batch(body, keys)

  expect_identical(out$gene, c("BRAF", "TP53"))
})

test_that("a variant VEP returned nothing for keeps its row", {
  keys <- c(vep_key("1", 1, "A", "T"), vep_key("2", 2, "C", "G"))
  out <- vep_parse_batch(list(), keys)

  expect_identical(nrow(out), 2L)
  expect_true(all(is.na(out$gene)))
})

# --- Transcript choice -------------------------------------------------------

test_that("MANE Select wins over everything else", {
  element <- list(
    most_severe_consequence = "missense_variant",
    transcript_consequences = list(
      list(gene_symbol = "A", consequence_terms = list("missense_variant")),
      list(
        gene_symbol = "B",
        consequence_terms = list("intron_variant"),
        mane_select = "NM_1"
      )
    )
  )
  expect_identical(vep_parse_element(element)$gene, "B")
})

test_that("between two MANE Select transcripts, the more severe one wins", {
  # 2-232540713-T-C: VEP lists the neighbor's MANE Select transcript first,
  # downstream of CHRND, and the splice donor hit in CHRNG second.
  element <- list(
    most_severe_consequence = "splice_donor_variant",
    transcript_consequences = list(
      list(
        gene_symbol = "CHRND",
        consequence_terms = list("downstream_gene_variant"),
        mane_select = "NM_000751.3"
      ),
      list(
        gene_symbol = "CHRNG",
        consequence_terms = list("splice_donor_variant")
      ),
      list(
        gene_symbol = "CHRNG",
        consequence_terms = list("splice_donor_variant"),
        mane_select = "NM_005199.5"
      )
    )
  )
  out <- vep_parse_element(element)
  expect_identical(out$gene, "CHRNG")
  expect_identical(out$mane, "NM_005199.5")
  expect_identical(out$consequence, "splice_donor_variant")
})

test_that("a MANE Select tie keeps the first listed", {
  element <- list(
    most_severe_consequence = "missense_variant",
    transcript_consequences = list(
      list(
        gene_symbol = "A",
        consequence_terms = list("missense_variant"),
        mane_select = "NM_1"
      ),
      list(
        gene_symbol = "B",
        consequence_terms = list("missense_variant"),
        mane_select = "NM_2"
      )
    )
  )
  expect_identical(vep_parse_element(element)$gene, "A")
})

test_that("MANE Plus Clinical is reported when MANE Select only sits near the site", {
  # 9-21994300-A-T is a missense variant in exon 1 beta of CDKN2A. The only
  # MANE transcript of CDKN2A at the site is its MANE Plus Clinical
  # transcript, and the one MANE Select transcript there is upstream of
  # CDKN2B-AS1. The reply is trimmed to five of its 31 transcripts.
  body <- read_fixture("vep_cdkn2a_exon1beta.json")
  expect_identical(body[[1]]$input, "9 21994300 . A T . . .")
  out <- vep_parse_batch(body, vep_key("9", 21994300, "A", "T"))

  expect_identical(out$gene, "CDKN2A")
  expect_identical(out$consequence, "missense_variant")
  expect_identical(out$transcript, "ENST00000579755")
  expect_identical(out$mane_plus_clinical, "NM_058195.4")
  # `mane` is the MANE Select id, and this transcript has none.
  expect_true(is.na(out$mane))
})

test_that("a variant coding on MANE Select stays there when MANE Plus Clinical is more severe", {
  # 9-21971098-C-A is in exon 2 of CDKN2A, which the two MANE transcripts
  # read in two reading frames: synonymous on MANE Select (p16) and
  # stop_gained on MANE Plus Clinical (p14ARF). The reply is trimmed to four
  # of its transcripts.
  body <- read_fixture("vep_cdkn2a_exon2.json")
  expect_identical(body[[1]]$input, "9 21971098 . C A . . .")
  expect_identical(body[[1]]$most_severe_consequence, "stop_gained")
  out <- vep_parse_batch(body, vep_key("9", 21971098, "C", "A"))

  expect_identical(out$gene, "CDKN2A")
  expect_identical(out$transcript, "ENST00000304494")
  expect_identical(out$consequence, "synonymous_variant")
  expect_identical(out$mane, "NM_000077.5")
  expect_true(is.na(out$mane_plus_clinical))
})

test_that("a MANE Select intron hit gives way to a more severe MANE Plus Clinical hit", {
  # 12-25215521-G-A is in exon 4A of KRAS, which only the MANE Plus Clinical
  # transcript has: stop_gained there, intron_variant on MANE Select. The
  # reply is trimmed to the two MANE transcripts.
  body <- read_fixture("vep_kras_exon4a.json")
  expect_identical(body[[1]]$input, "12 25215521 . G A . . .")
  out <- vep_parse_batch(body, vep_key("12", 25215521, "G", "A"))

  expect_identical(out$gene, "KRAS")
  expect_identical(out$transcript, "ENST00000256078")
  expect_identical(out$consequence, "stop_gained")
  expect_identical(out$mane_plus_clinical, "NM_033360.4")
  expect_true(is.na(out$mane))
})

test_that("a MANE Select splice region hit in an intron gives way to MANE Plus Clinical", {
  # 3-38579495-G-A is SCN5A p.Gln1077Ter on the MANE Plus Clinical
  # transcript. On MANE Select it is a splice region position in an intron,
  # and splice_region_variant ranks ahead of coding_sequence_variant, so the
  # rank of the term cannot say that the variant is outside the coding
  # sequence. The reply is trimmed to the two MANE transcripts.
  body <- read_fixture("vep_scn5a_splice_region.json")
  element <- body[[1]]
  expect_identical(element$input, "3 38579495 . G A . . .")
  select <- Filter(
    function(tc) !is.null(tc$mane_select),
    element$transcript_consequences
  )[[1]]
  expect_identical(
    unlist(select$consequence_terms),
    c(
      "splice_region_variant",
      "splice_polypyrimidine_tract_variant",
      "intron_variant"
    )
  )
  expect_null(select$cds_start)
  expect_null(select$cds_end)

  out <- vep_parse_batch(body, vep_key("3", 38579495, "G", "A"))
  expect_identical(out$gene, "SCN5A")
  expect_identical(out$transcript, "ENST00000413689")
  expect_identical(out$consequence, "stop_gained")
  expect_identical(out$mane_plus_clinical, "NM_001099404.2")
  expect_true(is.na(out$mane))
})

test_that("a consequence is in the coding sequence by its cds fields or its terms", {
  inside <- function(...) vep_in_coding_sequence(list(...))
  # VEP sends both fields, or one of them for a deletion across an exon edge.
  expect_true(inside(cds_start = 215, cds_end = 215))
  expect_true(inside(
    cds_end = 454,
    consequence_terms = list("splice_acceptor_variant", "intron_variant")
  ))
  expect_true(inside(
    cds_start = 3840,
    consequence_terms = list("splice_donor_variant", "intron_variant")
  ))
  # An element saved without the fields is read by its terms.
  expect_true(inside(consequence_terms = list("synonymous_variant")))
  expect_true(inside(
    consequence_terms = list("splice_region_variant", "synonymous_variant")
  ))
  expect_true(inside(consequence_terms = list("coding_sequence_variant")))
  # Splice terms rank ahead of coding_sequence_variant and say nothing here.
  expect_false(inside(
    consequence_terms = list("splice_region_variant", "intron_variant")
  ))
  expect_false(inside(consequence_terms = list("splice_acceptor_variant")))
  expect_false(inside(consequence_terms = list("splice_donor_variant")))
  expect_false(inside(consequence_terms = list("5_prime_UTR_variant")))
  expect_false(inside(consequence_terms = list("intron_variant")))
  expect_false(inside(gene_symbol = "A"))
})

# One MANE Select and one MANE Plus Clinical transcript with the given terms.
vep_mane_pair <- function(select_term, plus_term) {
  list(
    transcript_consequences = list(
      list(
        gene_symbol = "PLUS",
        consequence_terms = list(plus_term),
        mane_plus_clinical = "NM_2"
      ),
      list(
        gene_symbol = "SELECT",
        consequence_terms = list(select_term),
        mane_select = "NM_1"
      )
    )
  )
}

test_that("MANE Plus Clinical replaces MANE Select only from outside a coding sequence", {
  pick <- function(select_term, plus_term) {
    vep_pick_transcript(vep_mane_pair(select_term, plus_term))$gene_symbol
  }
  # Outside a coding sequence, and MANE Plus Clinical is more severe.
  expect_identical(pick("intron_variant", "stop_gained"), "PLUS")
  expect_identical(pick("5_prime_UTR_variant", "missense_variant"), "PLUS")
  expect_identical(pick("3_prime_UTR_variant", "missense_variant"), "PLUS")
  expect_identical(
    pick("non_coding_transcript_exon_variant", "missense_variant"),
    "PLUS"
  )
  expect_identical(pick("downstream_gene_variant", "intron_variant"), "PLUS")
  # In a coding sequence, whatever MANE Plus Clinical says.
  expect_identical(pick("synonymous_variant", "stop_gained"), "SELECT")
  expect_identical(pick("missense_variant", "stop_gained"), "SELECT")
  expect_identical(pick("coding_sequence_variant", "stop_gained"), "SELECT")
  # Outside a coding sequence, and MANE Plus Clinical is no more severe.
  expect_identical(pick("intron_variant", "intron_variant"), "SELECT")
  expect_identical(pick("3_prime_UTR_variant", "intron_variant"), "SELECT")
  # A splice region position is outside the coding sequence unless VEP gives
  # it a coding position.
  expect_identical(pick("splice_region_variant", "stop_gained"), "PLUS")
  expect_identical(pick("splice_region_variant", "intron_variant"), "SELECT")
  exonic <- vep_mane_pair("splice_region_variant", "stop_gained")
  exonic$transcript_consequences[[2]]$cds_start <- 3229L
  expect_identical(vep_pick_transcript(exonic)$gene_symbol, "SELECT")
})

test_that("with no MANE Select transcript, MANE Plus Clinical wins over the rest", {
  element <- list(
    most_severe_consequence = "stop_gained",
    transcript_consequences = list(
      list(gene_symbol = "A", consequence_terms = list("stop_gained")),
      list(
        gene_symbol = "B",
        consequence_terms = list("intron_variant"),
        mane_plus_clinical = "NM_1"
      ),
      list(
        gene_symbol = "C",
        consequence_terms = list("missense_variant"),
        mane_plus_clinical = "NM_2"
      ),
      list(
        gene_symbol = "D",
        consequence_terms = list("missense_variant"),
        mane_plus_clinical = "NM_3"
      )
    )
  )
  out <- vep_parse_element(element)
  # The most severe of the MANE Plus Clinical ones, the first listed on a tie.
  expect_identical(out$gene, "C")
  expect_identical(out$mane_plus_clinical, "NM_2")
  expect_true(is.na(out$mane))
})

test_that("a MANE Select pick has no MANE Plus Clinical id", {
  body <- read_fixture("vep_region.json")
  out <- vep_parse_element(body[[1]])

  expect_false(is.na(out$mane))
  expect_true(is.na(out$mane_plus_clinical))
  expect_true("mane_plus_clinical" %in% names(vep_empty_row()))
})

test_that("a MANE Select transcript with an unknown term ranks last", {
  element <- list(
    most_severe_consequence = "intron_variant",
    transcript_consequences = list(
      list(
        gene_symbol = "A",
        consequence_terms = list("not_a_term"),
        mane_select = "NM_1"
      ),
      list(
        gene_symbol = "B",
        consequence_terms = list("NMD_transcript_variant", "intron_variant"),
        mane_select = "NM_2"
      ),
      list(gene_symbol = "C", mane_select = "NM_3")
    )
  )
  expect_identical(vep_parse_element(element)$gene, "B")
})

test_that("the severity order is the Ensembl table's", {
  order <- vep_consequence_order()
  expect_false(anyDuplicated(order) > 0)
  expect_lt(
    match("splice_donor_variant", order),
    match("downstream_gene_variant", order)
  )
  expect_identical(order[[1]], "transcript_ablation")
  expect_identical(order[[length(order)]], "sequence_variant")
})

test_that("without MANE, the most severe consequence wins", {
  # Taking the first transcript outright reports an arbitrary one, often
  # non-coding, which makes the consequence look milder than it is.
  element <- list(
    most_severe_consequence = "stop_gained",
    transcript_consequences = list(
      list(gene_symbol = "A", consequence_terms = list("intron_variant")),
      list(gene_symbol = "B", consequence_terms = list("stop_gained"))
    )
  )
  expect_identical(vep_parse_element(element)$gene, "B")
})

test_that("a variant with no transcripts still reports its consequence", {
  element <- list(
    most_severe_consequence = "intergenic_variant",
    transcript_consequences = list()
  )
  out <- vep_parse_element(element)

  expect_identical(out$consequence, "intergenic_variant")
  expect_true(is.na(out$gene))
})

# --- Region strings ----------------------------------------------------------

test_that("a region string is the VCF-like form VEP expects", {
  expect_identical(
    vep_region("7", 140753336, "A", "T"),
    "7 140753336 . A T . . ."
  )
  expect_identical(
    vep_region("chr7", 140753336, "a", "t"),
    "7 140753336 . A T . . ."
  )
})

test_that("no variants is no_data and never reaches the network", {
  reset_transport()
  expect_identical(
    vep_variants(character(), integer(), character(), character())$status,
    "no_data"
  )
})

test_that("components of unequal length are refused before any request", {
  # R would recycle the shorter vectors into variants nobody asked for.
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json("[]")
  })

  expect_error(
    vep_variants(c("1", "2"), 1, "A", "T"),
    "chrom, pos, ref and alt have to be the same length"
  )
  expect_error(
    vep_variants_all(c("1", "2"), c(1, 2), "A", "T"),
    "chrom, pos, ref and alt have to be the same length"
  )
  expect_false(called)
})

# --- Chunking through post_json_many -----------------------------------------

# A mock that answers each chunk with one element per variant it was sent,
# echoing the input line the way VEP does, so the match-back has something to
# match. `fail_when` makes a chunk fail when it returns TRUE for its inputs.
vep_chunk_mock <- function(seen, fail_when = function(inputs) FALSE) {
  function(req) {
    inputs <- unlist(req$body$data$variants, use.names = FALSE)
    seen$calls <- c(seen$calls, list(inputs))
    if (isTRUE(fail_when(inputs))) {
      return(httr2::response(status_code = 500))
    }
    elements <- lapply(inputs, function(input) {
      parts <- strsplit(input, " ", fixed = TRUE)[[1]]
      list(
        input = input,
        most_severe_consequence = "missense_variant",
        transcript_consequences = list(list(
          gene_symbol = paste0("GENE", parts[2]),
          consequence_terms = list("missense_variant")
        ))
      )
    })
    mock_json(jsonlite::toJSON(elements, auto_unbox = TRUE))
  }
}

test_that("vep_variants_all chunks the input and keeps input order", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(vep_chunk_mock(seen))

  res <- vep_variants_all(
    rep("1", 5),
    1:5,
    rep("A", 5),
    rep("T", 5),
    chunk_size = 2
  )

  expect_true(res$ok)
  expect_length(seen$calls, 3)
  expect_identical(lengths(seen$calls), c(2L, 2L, 1L))
  out <- biohttp::body_or_null(res)
  expect_identical(nrow(out), 5L)
  expect_identical(out$key, vep_key("1", 1:5, "A", "T"))
  expect_identical(out$gene, paste0("GENE", 1:5))
  expect_identical(out$status, rep("ok", 5))
})

test_that("a failed chunk degrades to NA rows with its status", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(vep_chunk_mock(
    seen,
    fail_when = function(inputs) any(grepl("^1 3 ", inputs))
  ))

  res <- vep_variants_all(
    rep("1", 5),
    1:5,
    rep("A", 5),
    rep("T", 5),
    chunk_size = 2
  )

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(nrow(out), 5L)
  # Rows 3 and 4 were the failed chunk. They keep their place.
  expect_identical(out$gene, c("GENE1", "GENE2", NA, NA, "GENE5"))
  expect_identical(out$status, c("ok", "ok", "error", "error", "ok"))
  reset_transport()
})

test_that("when every chunk fails the failing envelope comes back", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 503)
  })

  res <- vep_variants_all("1", 1, "A", "T")

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$source, "VEP")
  reset_transport()
})

test_that("the chunk size may not exceed the service limit", {
  reset_transport()
  expect_error(
    vep_variants_all("1", 1, "A", "T", chunk_size = VEP_BATCH + 1),
    "chunk_size"
  )
  expect_error(vep_variants_all("1", 1, "A", "T", chunk_size = 0), "chunk_size")
})

test_that("vep_variants_all sends the options and refuses dbNSFP", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json("[]")
  })

  vep_variants_all(
    "1",
    1,
    "A",
    "T",
    options = c(vep_default_options(), list(REVEL = 1))
  )
  expect_match(url, "REVEL=1", fixed = TRUE)

  expect_error(
    vep_variants_all("1", 1, "A", "T", options = list(dbNSFP = "x")),
    "dbNSFP"
  )
})

test_that("no variants is no_data without a request", {
  reset_transport()
  expect_identical(
    vep_variants_all(character(), integer(), character(), character())$status,
    "no_data"
  )
})

# --- Sorted, deduplicated, and throttled before dispatch ---------------------

test_that("vep_variants_all sorts into genome order before chunking", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(vep_chunk_mock(seen))

  # These are out of genome order: chrX before chr1, and descending position
  # within chr1.
  res <- vep_variants_all(
    c("X", "1", "1"),
    c(500, 300, 100),
    c("A", "A", "A"),
    c("T", "T", "T"),
    chunk_size = 2
  )

  expect_true(res$ok)
  # Chunk 1 dispatches chr1:100 then chr1:300, in genome order; chunk 2
  # dispatches chrX:500.
  expect_identical(
    seen$calls[[1]],
    c("1 100 . A T . . .", "1 300 . A T . . .")
  )
  expect_identical(seen$calls[[2]], "X 500 . A T . . .")

  out <- biohttp::body_or_null(res)
  # The output stays in the original input order, whatever the dispatch
  # order.
  expect_identical(
    out$key,
    vep_key(
      c("X", "1", "1"),
      c(500, 300, 100),
      c("A", "A", "A"),
      c("T", "T", "T")
    )
  )
})

test_that("a repeated variant is sent once and every occurrence gets the same answer", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(vep_chunk_mock(seen))

  # Positions 1 and 3 are the same variant, as a multiallelic split can
  # produce.
  res <- vep_variants_all(
    c("1", "1", "1"),
    c(100, 200, 100),
    c("A", "A", "A"),
    c("T", "G", "T"),
    chunk_size = 10
  )

  expect_true(res$ok)
  # Two distinct variants are dispatched, not three.
  expect_length(unlist(seen$calls), 2)
  out <- biohttp::body_or_null(res)
  expect_identical(nrow(out), 3L)
  expect_identical(out$gene[[1]], out$gene[[3]])
  expect_identical(out$status, rep("ok", 3))
})

test_that("vep_variants_all applies a default throttle for VEP's host", {
  reset_transport()
  captured <- "unset"
  httr2::local_mocked_responses(function(req) {
    captured <<- req$policies$throttle_realm
    mock_json("[]")
  })

  vep_variants_all("1", 1, "A", "T")
  expect_identical(captured, "rest.ensembl.org")

  # A fresh cache, or the second call (same URL and body as the first) would
  # be served from the success-only cache and never re-dispatch.
  reset_transport()
  captured <- "unset"
  vep_variants_all("1", 1, "A", "T", throttle = NULL)
  expect_null(captured)
})

# --- Trap: the mitochondrion is MT -------------------------------------------

test_that("M and chrM are sent as MT", {
  # VEP answers intergenic_variant for a variant sent on `M`, with no error.
  # MT is the name Ensembl uses.
  expect_identical(vep_region("chrM", 3243, "A", "G"), "MT 3243 . A G . . .")
  expect_identical(vep_region("M", 3243, "A", "G"), "MT 3243 . A G . . .")
  expect_identical(vep_region("MT", 3243, "A", "G"), "MT 3243 . A G . . .")
  # The key keeps the form the caller wrote.
  expect_identical(vep_key("chrM", 3243, "A", "G"), "M-3243-A-G")
})

test_that("a variant written as chrM gets the MT result under its own key", {
  # The reply to `MT 3243 . A G . . .`, the MELAS variant in MT-TL1.
  body <- read_fixture("vep_region_mt.json")
  expect_identical(body[[1]]$input, "MT 3243 . A G . . .")

  out <- vep_parse_batch(body, vep_key("chrM", 3243, "A", "G"))
  expect_identical(out$key, "M-3243-A-G")
  expect_identical(out$gene, "MT-TL1")
  expect_identical(out$consequence, "non_coding_transcript_exon_variant")
})

test_that("vep_variants lines a chrM row up with the caller's input", {
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "vep_region_mt.json"),
    warn = FALSE
  )
  sent <- NULL
  httr2::local_mocked_responses(function(req) {
    sent <<- req$body$data
    mock_json(paste(fixture, collapse = ""))
  })

  res <- vep_variants("chrM", 3243, "A", "G")

  expect_identical(sent$variants, list("MT 3243 . A G . . ."))
  expect_true(res$ok)
  expect_null(res$detail)
  out <- biohttp::body_or_null(res)
  expect_identical(out$key, vep_key("chrM", 3243, "A", "G"))
  expect_identical(out$gene, "MT-TL1")
})

test_that("vep_variants_all sends M, chrM and MT once and fills every row", {
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "vep_region_mt.json"),
    warn = FALSE
  )
  sent <- list()
  httr2::local_mocked_responses(function(req) {
    sent <<- c(sent, list(req$body$data$variants))
    mock_json(paste(fixture, collapse = ""))
  })

  chrom <- c("chrM", "MT", "M")
  res <- vep_variants_all(chrom, rep(3243, 3), rep("A", 3), rep("G", 3))

  expect_identical(sent, list(list("MT 3243 . A G . . .")))
  expect_true(res$ok)
  expect_null(res$detail)
  out <- biohttp::body_or_null(res)
  expect_identical(out$key, vep_key(chrom, 3243, "A", "G"))
  expect_identical(out$key, c("M-3243-A-G", "MT-3243-A-G", "M-3243-A-G"))
  expect_identical(out$gene, rep("MT-TL1", 3))
  expect_identical(out$status, rep("ok", 3))
})

# --- REVEL on another transcript of the gene ---------------------------------

test_that("REVEL is read from a transcript with the same amino acid change", {
  # BRAF V600E with REVEL=1. VEP puts REVEL on ENST00000288602 and leaves it
  # off the MANE Select transcript, ENST00000646891. Both report V/E.
  body <- read_fixture("vep_revel_braf.json")
  picked <- vep_pick_transcript(body[[1]])
  expect_identical(picked$transcript_id, "ENST00000646891")
  expect_null(picked$revel)

  out <- vep_parse_element(body[[1]])
  expect_identical(out$transcript, "ENST00000646891")
  expect_identical(out$amino_acids, "V/E")
  expect_equal(out$revel, 0.931)
})

test_that("REVEL is not taken from another gene or another amino acid change", {
  element <- list(
    most_severe_consequence = "missense_variant",
    transcript_consequences = list(
      list(
        gene_id = "ENSG1",
        amino_acids = "V/E",
        consequence_terms = list("missense_variant"),
        mane_select = "NM_1"
      ),
      list(gene_id = "ENSG2", amino_acids = "V/E", revel = 0.9),
      list(gene_id = "ENSG1", amino_acids = "G/R", revel = 0.8),
      list(gene_id = "ENSG1", revel = 0.7)
    )
  )
  expect_true(is.na(vep_parse_element(element)$revel))

  # The picked transcript's own score is used when it has one.
  element$transcript_consequences[[1]]$revel <- 0.1
  element$transcript_consequences[[5]] <- list(
    gene_id = "ENSG1",
    amino_acids = "V/E",
    revel = 0.6
  )
  expect_equal(vep_parse_element(element)$revel, 0.1)
})

# --- Trap: VEP drops an input it cannot read ---------------------------------

# Five variants went out and three elements came back: VEP sent nothing for
# chromosome 99 or for the <DEL> allele, and an element with the consequence
# "?" and no transcripts for the "*" allele.
vep_unread_inputs <- function() {
  list(
    chrom = c("7", "99", "7", "7", "17"),
    pos = c(140753336, 100, 140753336, 140753336, 7676154),
    ref = c("A", "A", "A", "A", "G"),
    alt = c("T", "T", "<DEL>", "*", "C")
  )
}

test_that("vep_variants says how many variants VEP gave no result for", {
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "vep_region_unread.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    mock_json(paste(fixture, collapse = ""))
  })

  v <- vep_unread_inputs()
  res <- vep_variants(v$chrom, v$pos, v$ref, v$alt)

  expect_true(res$ok)
  # The "*" allele counts too: its element holds no result.
  expect_match(res$detail, "VEP gave no result for 3 of 5 variants")
  out <- biohttp::body_or_null(res)
  expect_identical(out$key, vep_key(v$chrom, v$pos, v$ref, v$alt))
  expect_identical(out$gene, c("BRAF", NA, NA, NA, "TP53"))
})

test_that("vep_variants_all gives a variant with no result the status no_data", {
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "vep_region_unread.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    mock_json(paste(fixture, collapse = ""))
  })

  v <- vep_unread_inputs()
  res <- vep_variants_all(v$chrom, v$pos, v$ref, v$alt)

  expect_true(res$ok)
  expect_match(res$detail, "VEP gave no result for 3 of 5 variants")
  expect_false(grepl("failed", res$detail, fixed = TRUE))
  out <- biohttp::body_or_null(res)
  expect_identical(out$key, vep_key(v$chrom, v$pos, v$ref, v$alt))
  expect_identical(out$gene, c("BRAF", NA, NA, NA, "TP53"))
  expect_identical(out$status, c("ok", "no_data", "no_data", "no_data", "ok"))
  expect_false("chunk_failed" %in% names(out))
})

test_that("an element with the consequence ? is not an answer", {
  body <- read_fixture("vep_region_unread.json")
  keys <- vep_key("7", 140753336, "A", c("T", "*"))

  expect_identical(vep_answered(body, keys), c(TRUE, FALSE))
})

test_that("the detail counts a failed chunk next to the variants with no result", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  # Three chunks of two, two and one. The first is answered without its
  # second variant, the second fails, the third is answered in full.
  httr2::local_mocked_responses(function(req) {
    inputs <- unlist(req$body$data$variants, use.names = FALSE)
    if (any(grepl("^1 3 ", inputs))) {
      return(httr2::response(status_code = 500))
    }
    elements <- lapply(inputs[!grepl("^1 2 ", inputs)], function(input) {
      list(
        input = input,
        most_severe_consequence = "missense_variant",
        transcript_consequences = list(list(
          gene_symbol = "GENE",
          consequence_terms = list("missense_variant")
        ))
      )
    })
    mock_json(jsonlite::toJSON(elements, auto_unbox = TRUE))
  })

  res <- vep_variants_all(
    rep("1", 5),
    1:5,
    rep("A", 5),
    rep("T", 5),
    chunk_size = 2
  )

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$status, c("ok", "no_data", "error", "error", "ok"))
  expect_match(res$detail, "VEP gave no result for 1 of 5 variants")
  expect_match(
    res$detail,
    "2 of 5 variants were in a request that failed (error: 2)",
    fixed = TRUE
  )
  reset_transport()
})

test_that("a result with every variant answered has no detail", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(vep_chunk_mock(seen))

  expect_null(vep_variants(c("1", "1"), 1:2, c("A", "A"), c("T", "T"))$detail)
  reset_transport()
  res <- vep_variants_all(c("1", "1"), 1:2, c("A", "A"), c("T", "T"))
  expect_null(res$detail)
  expect_identical(biohttp::body_or_null(res)$status, c("ok", "ok"))
})

test_that("the consequence of an allele VEP cannot read is NA, not a question mark", {
  body <- read_fixture("vep_region_unread.json")
  unread <- body[[2]]
  expect_identical(unread$allele_string, "A/*")
  expect_identical(unread$most_severe_consequence, "?")

  expect_true(is.na(vep_parse_element(unread)$consequence))
  # The same on a transcript that carries the mark.
  element <- list(
    most_severe_consequence = "?",
    transcript_consequences = list(list(
      gene_symbol = "A",
      consequence_terms = list("?")
    ))
  )
  expect_true(is.na(vep_parse_element(element)$consequence))
})

# --- Assembly ----------------------------------------------------------------

test_that("GRCh37 positions go to the GRCh37 server and GRCh38 is the default", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json("[]")
  })

  vep_variants("7", 140753336, "A", "T")
  vep_variants("7", 140453136, "A", "T", assembly = "GRCh37")
  # A cold cache, or the two calls below would be served from it.
  reset_transport()
  vep_variants_all("7", 140753336, "A", "T", throttle = NULL)
  vep_variants_all(
    "7",
    140453136,
    "A",
    "T",
    throttle = NULL,
    assembly = "GRCh37"
  )

  hosts <- sub("^https://([^/]+)/.*$", "\\1", urls)
  expect_identical(
    hosts,
    rep(c("rest.ensembl.org", "grch37.rest.ensembl.org"), 2)
  )
  # The route is the same on both servers.
  expect_length(unique(sub("^https://[^/]+([^?]+).*$", "\\1", urls)), 1)
  reset_transport()
})

test_that("assembly is matched without case and takes the UCSC names", {
  expect_identical(vep_assembly(c("GRCh38", "GRCh37")), "GRCh38")
  expect_identical(vep_assembly("GRCh38"), "GRCh38")
  expect_identical(vep_assembly("grch38"), "GRCh38")
  expect_identical(vep_assembly("hg38"), "GRCh38")
  expect_identical(vep_assembly("GRCh37"), "GRCh37")
  expect_identical(vep_assembly("grch37"), "GRCh37")
  expect_identical(vep_assembly("hg19"), "GRCh37")
  expect_identical(vep_assembly("HG19"), "GRCh37")

  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json("[]")
  })
  vep_variants("7", 140453136, "A", "T", assembly = "hg19")
  expect_match(url, "https://grch37.rest.ensembl.org/", fixed = TRUE)
})

test_that("an unknown assembly is refused before any request", {
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json("[]")
  })

  expect_error(
    vep_variants("7", 1, "A", "T", assembly = "hg18"),
    "`assembly` has to be"
  )
  expect_error(
    vep_variants_all("7", 1, "A", "T", assembly = "T2T"),
    "`assembly` has to be"
  )
  # A name cut short is not guessed at.
  expect_error(vep_variants("7", 1, "A", "T", assembly = "GRCh3"), "assembly")
  expect_error(vep_assembly(c("GRCh37", "GRCh38")), "assembly")
  expect_error(vep_assembly(37), "assembly")
  expect_false(called)
})

test_that("GRCh37 asks for the canonical mark unless the caller set it", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json("[]")
  })
  flags <- function(url) sub("^.*\\?", "", url)

  vep_variants("7", 140453136, "A", "T", assembly = "GRCh37")
  vep_variants_all(
    "7",
    140453137,
    "A",
    "T",
    throttle = NULL,
    assembly = "GRCh37"
  )
  vep_variants(
    "7",
    140453138,
    "A",
    "T",
    options = c(vep_default_options(), list(canonical = 0)),
    assembly = "GRCh37"
  )
  vep_variants("7", 140753336, "A", "T")

  default_flags <- "AlphaMissense=1&mane=1&numbers=1&vcf_string=1"
  expect_identical(flags(urls[[1]]), paste0(default_flags, "&canonical=1"))
  expect_identical(flags(urls[[2]]), paste0(default_flags, "&canonical=1"))
  # The caller turned the flag off, and it stays off.
  expect_identical(flags(urls[[3]]), default_flags)
  # GRCh38 is sent what it was always sent.
  expect_identical(flags(urls[[4]]), default_flags)

  expect_identical(
    vep_assembly_options(list(canonical = 1, hgvs = 1), "GRCh37"),
    list(canonical = 1, hgvs = 1)
  )
  reset_transport()
})

test_that("a GRCh37 result has no MANE id and reports the canonical transcript", {
  # BRAF V600E at its GRCh37 position, 7-140453136-A-T, from the GRCh37
  # server with canonical=1. MANE exists on GRCh38 only.
  body <- read_fixture("vep_region_grch37.json")
  expect_identical(body[[1]]$assembly_name, "GRCh37")

  out <- vep_parse_batch(body, vep_key("7", 140453136, "A", "T"))
  expect_identical(out$gene, "BRAF")
  expect_identical(out$consequence, "missense_variant")
  expect_identical(out$transcript, "ENST00000288602")
  expect_true(out$canonical)
  expect_true(is.na(out$mane))
  expect_true(is.na(out$mane_plus_clinical))
})

test_that("on GRCh37 the canonical transcript is preferred among the most severe", {
  # BRCA1 c.5266dup at its GRCh37 position, 17-41209079-T-TG, with
  # canonical=1. It is a frameshift on twelve transcripts. VEP lists
  # ENST00000309486 first and marks ENST00000471181 canonical. The reply is
  # trimmed to three of them.
  body <- read_fixture("vep_grch37_brca1.json")
  element <- body[[1]]
  expect_identical(element$input, "17 41209079 . T TG . . .")
  expect_identical(element$assembly_name, "GRCh37")
  expect_identical(
    element$transcript_consequences[[1]]$transcript_id,
    "ENST00000309486"
  )

  out <- vep_parse_element(element)
  expect_identical(out$transcript, "ENST00000471181")
  expect_identical(out$consequence, "frameshift_variant")
  expect_true(out$canonical)

  # Without the mark, the first listed is reported, as before.
  unmarked <- element
  unmarked$transcript_consequences <- lapply(
    unmarked$transcript_consequences,
    function(tc) {
      tc$canonical <- NULL
      tc
    }
  )
  expect_identical(vep_parse_element(unmarked)$transcript, "ENST00000309486")
})

test_that("the canonical mark does not choose the transcript on GRCh38", {
  element <- list(
    assembly_name = "GRCh38",
    most_severe_consequence = "missense_variant",
    transcript_consequences = list(
      list(gene_symbol = "A", consequence_terms = list("missense_variant")),
      list(
        gene_symbol = "B",
        consequence_terms = list("missense_variant"),
        canonical = 1L
      )
    )
  )
  expect_identical(vep_parse_element(element)$gene, "A")

  element$assembly_name <- "GRCh37"
  expect_identical(vep_parse_element(element)$gene, "B")
  # A canonical transcript without the most severe consequence is not taken.
  element$transcript_consequences[[2]]$consequence_terms <- list(
    "intron_variant"
  )
  expect_identical(vep_parse_element(element)$gene, "A")
})

# --- Trap: hg19 chrM is another sequence -------------------------------------

test_that("on GRCh37 a variant on chrM or M is not sent and MT is", {
  # Ensembl's GRCh37 MT is rCRS. The chrM of UCSC hg19 is an older sequence
  # with other coordinates, so sending it as MT could annotate another base.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(vep_chunk_mock(seen))

  chrom <- c("chrM", "MT", "7", "M")
  pos <- c(3243, 3243, 140453136, 3243)
  res <- vep_variants(chrom, pos, rep("A", 4), rep("G", 4), assembly = "GRCh37")

  expect_identical(
    seen$calls,
    list(c("MT 3243 . A G . . .", "7 140453136 . A G . . ."))
  )
  expect_true(res$ok)
  expect_match(res$detail, "2 of 4 variants were not sent", fixed = TRUE)
  expect_match(res$detail, "NC_001807", fixed = TRUE)
  expect_match(res$detail, "rCRS", fixed = TRUE)
  out <- biohttp::body_or_null(res)
  expect_identical(out$key, vep_key(chrom, pos, "A", "G"))
  # The chrM and M rows do not take the answer of the MT row.
  expect_identical(out$gene, c(NA, "GENE3243", "GENE140453136", NA))
})

test_that("vep_variants_all gives a GRCh37 chrM variant a no_data row", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$calls <- list()
  httr2::local_mocked_responses(vep_chunk_mock(seen))

  chrom <- c("chrM", "MT", "7", "M")
  pos <- c(3243, 3243, 140453136, 3243)
  res <- vep_variants_all(
    chrom,
    pos,
    rep("A", 4),
    rep("G", 4),
    assembly = "hg19"
  )

  expect_identical(
    seen$calls,
    list(c("7 140453136 . A G . . .", "MT 3243 . A G . . ."))
  )
  expect_true(res$ok)
  expect_match(res$detail, "2 of 4 variants were not sent", fixed = TRUE)
  expect_false(grepl("VEP gave no result", res$detail, fixed = TRUE))
  out <- biohttp::body_or_null(res)
  expect_identical(out$key, vep_key(chrom, pos, "A", "G"))
  expect_identical(out$gene, c(NA, "GENE3243", "GENE140453136", NA))
  expect_identical(out$status, c("no_data", "ok", "ok", "no_data"))
})

test_that("a GRCh37 call with only chrM variants is no_data without a request", {
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json("[]")
  })

  one <- vep_variants("chrM", 3243, "A", "G", assembly = "GRCh37")
  all <- vep_variants_all(
    c("M", "chrM"),
    c(1, 2),
    c("A", "A"),
    c("G", "G"),
    assembly = "GRCh37"
  )

  for (res in list(one, all)) {
    expect_identical(res$status, "no_data")
    expect_match(res$detail, "NC_001807", fixed = TRUE)
  }
  expect_false(called)
})

# --- Genome order ------------------------------------------------------------

test_that("M sorts where MT does, after Y and before other sequences", {
  chrom <- c("GL000220.1", "M", "Y", "1", "chrM", "MT")
  pos <- c(1, 300, 1, 1, 100, 200)
  order <- vep_sort_order(chrom, pos, rep("A", 6), rep("T", 6))

  # 1, Y, then the three mitochondrial inputs by position, then the scaffold.
  expect_identical(chrom[order], c("1", "Y", "chrM", "MT", "M", "GL000220.1"))
})

test_that("mane_plus_clinical is the last column of the batch table", {
  element <- list(
    input = "7 140753336 . A T . . .",
    most_severe_consequence = "missense_variant",
    transcript_consequences = list(list(
      gene_symbol = "BRAF",
      consequence_terms = list("missense_variant"),
      mane_select = "NM_004333.6"
    ))
  )
  out <- vep_parse_batch(list(element), "7-140753336-A-T")
  expect_identical(
    utils::tail(names(out), 2L),
    c("clin_sig", "mane_plus_clinical")
  )
  expect_identical(names(out)[1:4], c("key", "gene", "consequence", "mane"))
})
