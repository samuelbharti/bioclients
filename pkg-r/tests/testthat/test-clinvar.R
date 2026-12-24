# --- Recorded fixture --------------------------------------------------------

test_that("the recorded ClinVar fixture parses to the expected record", {
  record <- read_fixture("clinvar_40389.json")
  out <- clinvar_parse_record(record, "40389")

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 1L)
  expect_identical(out$uid, "40389")
  expect_identical(out$accession, "VCV000040389")
  expect_identical(out$title, "NM_004333.6(BRAF):c.1799T>G (p.Val600Gly)")
  expect_identical(out$significance, "Pathogenic")
  expect_identical(out$review_status, "reviewed by expert panel")
  expect_identical(out$last_evaluated, "2020/06/25 00:00")
  expect_identical(out$conditions, "RASopathy")
})

test_that("significance is read from the germline block, not the top level", {
  # ClinVar nests the classification under germline_classification. Reading a
  # top-level `description` would find nothing and report NA for every record.
  record <- read_fixture("clinvar_40389.json")
  expect_identical(
    clinvar_parse_record(record)$significance,
    record$germline_classification$description
  )
})

test_that("an absent record parses to NULL", {
  expect_null(clinvar_parse_record(NULL, "40389"))
})

# --- Somatic classifications -------------------------------------------------

test_that("a somatic-only record has NA significance, not an empty string", {
  # ClinVar sends an empty germline block for a record with only somatic
  # classifications. Its description is "", which would read as a value.
  record <- list(
    accession = "VCV000000001",
    germline_classification = list(
      description = "",
      review_status = "",
      trait_set = list()
    ),
    oncogenicity_classification = list(description = "Oncogenic")
  )
  out <- clinvar_parse_record(record, "1")

  expect_true(is.na(out$significance))
  expect_identical(out$oncogenicity, "Oncogenic")
})

test_that("clinical impact and oncogenicity are read from esummary", {
  # The bodies come from clinvar_two_record_mock() below. BRAF V600E (13961)
  # carries both somatic classifications. V600G (40389) sends both blocks
  # with an empty description.
  body <- read_fixture("clinvar_esummary_rs113488022.json")

  v600e <- clinvar_parse_record(body$result[["13961"]], "13961")
  expect_identical(v600e$clinical_impact, "Tier I - Strong")
  expect_identical(v600e$oncogenicity, "Oncogenic")

  v600g <- clinvar_parse_record(body$result[["40389"]], "40389")
  expect_true(is.na(v600g$clinical_impact))
  expect_true(is.na(v600g$oncogenicity))
})

test_that("the new columns come after the existing ones", {
  out <- clinvar_parse_record(read_fixture("clinvar_40389.json"), "40389")

  expect_identical(
    names(out),
    c(
      "uid",
      "accession",
      "title",
      "significance",
      "review_status",
      "last_evaluated",
      "conditions",
      "clinical_impact",
      "oncogenicity",
      "clinical_impact_review_status",
      "oncogenicity_review_status"
    )
  )
  # The single-record fixture has no somatic blocks at all.
  expect_true(is.na(out$clinical_impact))
  expect_true(is.na(out$oncogenicity))
  expect_identical(out$clinical_impact_review_status, NA_character_)
  expect_identical(out$oncogenicity_review_status, NA_character_)
})

test_that("each classification has its own review status", {
  # BRAF V600E (VCV000013961) has all three classifications. BRAF L597Q
  # (VCV005021198) has oncogenicity only, and ClinVar sends "" as the review
  # status of the two it does not have.
  body <- read_fixture("clinvar_esummary_hgvs_v600e.json")

  all_three <- clinvar_parse_record(body$result[["13961"]], "13961")
  expect_identical(
    all_three$review_status,
    "criteria provided, conflicting classifications"
  )
  expect_identical(
    all_three$clinical_impact_review_status,
    "criteria provided, multiple submitters"
  )
  expect_identical(
    all_three$oncogenicity_review_status,
    "criteria provided, single submitter"
  )

  somatic_only <- clinvar_parse_record(body$result[["5021198"]], "5021198")
  expect_identical(somatic_only$review_status, NA_character_)
  expect_identical(somatic_only$clinical_impact_review_status, NA_character_)
  expect_identical(somatic_only$oncogenicity, "Likely oncogenic")
  expect_identical(
    somatic_only$oncogenicity_review_status,
    "criteria provided, single submitter"
  )
})

# --- Conditions --------------------------------------------------------------

test_that("several traits collapse into one string", {
  germline <- list(
    trait_set = list(
      list(trait_name = "RASopathy"),
      list(trait_name = "Noonan syndrome")
    )
  )
  expect_identical(clinvar_conditions(germline), "RASopathy; Noonan syndrome")
})

test_that("duplicate trait names appear once", {
  germline <- list(
    trait_set = list(
      list(trait_name = "RASopathy"),
      list(trait_name = "RASopathy")
    )
  )
  expect_identical(clinvar_conditions(germline), "RASopathy")
})

test_that("no trait set is NA instead of an empty string", {
  expect_true(is.na(clinvar_conditions(list())))
  expect_true(is.na(clinvar_conditions(NULL)))
})

# --- Categories --------------------------------------------------------------

test_that("conflicting is tested before pathogenic", {
  # A conflicting record almost always contains the word "pathogenic" too, so
  # checking pathogenic first would file every conflicting record as pathogenic.
  # That turns a disputed call into a confident one.
  expect_identical(
    clinvar_category("Conflicting interpretations of pathogenicity"),
    "Conflicting"
  )
  expect_identical(clinvar_category("Pathogenic"), "Pathogenic / likely")
  expect_identical(clinvar_category("Likely pathogenic"), "Pathogenic / likely")
})

test_that("the remaining categories bucket as expected", {
  expect_identical(clinvar_category("Benign"), "Benign / likely")
  expect_identical(clinvar_category("Likely benign"), "Benign / likely")
  expect_identical(clinvar_category("Uncertain significance"), "Uncertain")
  expect_identical(clinvar_category("drug response"), "Other")
  expect_identical(clinvar_category(NULL), "Other")
})

test_that("a missing significance has no category", {
  # A somatic-only record has NA significance. Calling it "Other" would group
  # it with drug response and risk factor.
  expect_identical(clinvar_category(NA), NA_character_)
  expect_identical(clinvar_category(""), NA_character_)
})

test_that("a vector of significances gets one category each", {
  expect_identical(
    clinvar_category(c(
      "Conflicting interpretations of pathogenicity",
      "Likely benign",
      NA,
      "drug response",
      "Uncertain significance"
    )),
    c("Conflicting", "Benign / likely", NA, "Other", "Uncertain")
  )
})

# --- The client half ---------------------------------------------------------

test_that("clinvar_classification chains esearch into esummary", {
  reset_transport()
  record <- paste(
    readLines(
      testthat::test_path("fixtures", "clinvar_40389.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  seen <- character()
  httr2::local_mocked_responses(function(req) {
    seen <<- c(seen, req$url)
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json('{"esearchresult":{"idlist":["40389"]}}'))
    }
    mock_json(paste0('{"result":{"40389":', record, "}}"))
  })

  res <- clinvar_classification("rs113488022")

  expect_true(res$ok)
  expect_identical(res$source, "ClinVar")
  expect_identical(biohttp::body_or_null(res)$accession, "VCV000040389")
  expect_length(seen, 2)
  expect_match(seen[1], "esearch")
  expect_match(seen[2], "esummary")
})

test_that("an empty idlist stops before esummary", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"esearchresult":{"idlist":[]}}')
  })

  res <- clinvar_classification("rs000000000")

  expect_identical(res$status, "no_data")
  # Only esearch is called. With no UID to ask about, an esummary request
  # would be a second round trip that cannot succeed.
  expect_identical(calls, 1L)
})

test_that("a blank term is no_data and never reaches the network", {
  reset_transport()
  expect_identical(clinvar_classification("")$status, "no_data")
})

test_that("a failed esearch passes its envelope straight through", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 500)
  })
  res <- clinvar_classification("rs113488022")

  expect_false(res$ok)
  expect_identical(res$status, "error")
  reset_transport()
})

# --- A term that matches several records -------------------------------------

# Answers from the two recorded rs113488022 bodies and keeps every URL asked
# for. Both are replies to the client's own requests: esearch with
# term=rs113488022 and retmax=20, then esummary with id=40389,13961. ClinVar
# lists V600G (40389) before V600E (13961).
clinvar_two_record_mock <- function(seen) {
  esearch <- read_fixture_text("clinvar_esearch_rs113488022.json")
  esummary <- read_fixture_text("clinvar_esummary_rs113488022.json")
  function(req) {
    seen$urls <- c(seen$urls, req$url)
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json(esearch))
    }
    mock_json(esummary)
  }
}

test_that("an rsID that matches two records returns the first and says so", {
  # Without `allele` the row is V600G, not V600E. That stays the default so
  # existing code keeps working, and n_matches shows that the term matched
  # two records.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_two_record_mock(seen))

  res <- clinvar_classification("rs113488022")
  out <- biohttp::body_or_null(res)

  expect_identical(out$accession, "VCV000040389")
  expect_identical(out$n_matches, 2L)
  expect_length(seen$urls, 2)
  expect_match(seen$urls[[2]], "40389(%2C|,)13961")
})

test_that("allele picks the record that has that protein change", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_two_record_mock(seen))

  out <- biohttp::body_or_null(
    clinvar_classification("rs113488022", allele = "V600E")
  )

  expect_identical(out$accession, "VCV000013961")
  expect_identical(
    out$significance,
    "Conflicting classifications of pathogenicity"
  )
  expect_identical(out$n_matches, 1L)
  expect_length(seen$urls, 2)
})

test_that("allele takes the three-letter form too", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_two_record_mock(seen))

  out <- biohttp::body_or_null(
    clinvar_classification("rs113488022", allele = "p.Val600Glu")
  )

  expect_identical(out$accession, "VCV000013961")
})

test_that("an allele no record has is no_data, not the first record", {
  # A fallback to the first record here would give the caller a different
  # variant from the one asked for.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_two_record_mock(seen))

  res <- clinvar_classification("rs113488022", allele = "V600K")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "V600K", fixed = TRUE)
  expect_length(seen$urls, 2)
})

test_that("a blank or NA allele means no filter", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_two_record_mock(seen))

  out <- biohttp::body_or_null(
    clinvar_classification("rs113488022", allele = NA_character_)
  )

  expect_identical(out$accession, "VCV000040389")
  expect_identical(out$n_matches, 2L)
})

test_that("more than one allele is refused before any request", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"esearchresult":{"idlist":[]}}')
  })

  expect_error(
    clinvar_classification("rs113488022", allele = c("V600E", "V600K")),
    "single"
  )
  expect_identical(calls, 0L)
})

test_that("more than one term is refused before any request", {
  # Without the check, httr2 stops with an error about vector lengths that
  # does not name the argument.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"esearchresult":{"idlist":[]}}')
  })

  expect_error(
    clinvar_classification(c("rs113488022", "rs80357906")),
    "`term` expects one value"
  )
  expect_identical(calls, 0L)
})

test_that("a record esummary cannot summarise is skipped", {
  # ClinVar can list a UID it no longer has a summary for. esummary then sends
  # a record holding only `error`, and parsing that would give a row of NA.
  reset_transport()
  record <- paste(
    readLines(
      testthat::test_path("fixtures", "clinvar_40389.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) {
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json(
        '{"esearchresult":{"count":"2","idlist":["999","40389"]}}'
      ))
    }
    mock_json(paste0(
      '{"result":{"uids":["999","40389"],',
      '"999":{"error":"cannot get document summary","uid":"999"},',
      '"40389":',
      record,
      "}}"
    ))
  })

  out <- biohttp::body_or_null(clinvar_classification("rs113488022"))

  expect_identical(out$accession, "VCV000040389")
})

test_that("only error records is no_data, not a row of NA", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json('{"esearchresult":{"idlist":["999"]}}'))
    }
    mock_json(
      '{"result":{"999":{"error":"cannot get document summary","uid":"999"}}}'
    )
  })

  res <- clinvar_classification("rs113488022")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "no summary", fixed = TRUE)
})

test_that("retmax is sent, so the record limit is visible", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"esearchresult":{"idlist":[]}}')
  })

  clinvar_classification("rs113488022")

  expect_match(url, "retmax=20", fixed = TRUE)
})

test_that("protein changes are brought into the form ClinVar writes", {
  expect_identical(clinvar_protein_change("V600E"), "V600E")
  expect_identical(clinvar_protein_change("v600e"), "V600E")
  expect_identical(clinvar_protein_change("p.Val600Glu"), "V600E")
  expect_identical(clinvar_protein_change("p.(Val600Glu)"), "V600E")
  expect_identical(clinvar_protein_change("p.Arg213Ter"), "R213*")
  expect_identical(clinvar_protein_change("p.Gln1756fsTer74"), "Q1756fs")
  expect_identical(clinvar_protein_change("Q1756fs*74"), "Q1756fs")
})

test_that("a frameshift with its new residue is brought into that form", {
  # VEP and VariantValidator write the full HGVS frameshift, with the new
  # residue before fs: p.Gln1756ProfsTer74. ClinVar writes Q1756fs.
  expect_identical(clinvar_protein_change("p.Gln1756ProfsTer74"), "Q1756fs")
  expect_identical(clinvar_protein_change("p.(Gln1756ProfsTer74)"), "Q1756fs")
  expect_identical(clinvar_protein_change("p.Gln1756Profs*74"), "Q1756fs")
  expect_identical(clinvar_protein_change("p.Gln1756Profs"), "Q1756fs")
  expect_identical(clinvar_protein_change("Q1756Pfs*74"), "Q1756fs")
  expect_identical(clinvar_protein_change("q1756pfster74"), "Q1756fs")
})

test_that("a deletion or duplication is brought into ClinVar's form", {
  # "del" fits the three-letter residue pattern. Read as a residue, it would
  # turn p.Phe508del into Phe508del, which matches nothing.
  expect_identical(clinvar_protein_change("p.Phe508del"), "F508del")
  expect_identical(clinvar_protein_change("F508del"), "F508del")
  expect_identical(
    clinvar_protein_change("p.Ile507_Phe508del"),
    "I507_F508del"
  )
  expect_identical(clinvar_protein_change("p.(Lys10dup)"), "K10dup")
  # Not a residue: left as it is, so it matches nothing.
  expect_identical(clinvar_protein_change("p.Xyz508del"), "Xyz508del")
})

test_that("an in-frame deletion is found from the title", {
  # ClinVar leaves protein_change empty for CFTR F508del (VCV000007105), and
  # the change is only in the title.
  f508del <- list(
    title = "NM_000492.3(CFTR):c.1521_1523del (p.Phe508del)",
    protein_change = ""
  )
  compound <- list(
    title = "NM_000492.3(CFTR):c.[1521_1523delCTT;3080T>C]",
    protein_change = ""
  )
  expect_true(clinvar_has_protein_change(f508del, "F508del"))
  expect_false(clinvar_has_protein_change(f508del, "F508C"))
  expect_false(clinvar_has_protein_change(compound, "F508del"))
  expect_false(clinvar_has_protein_change(list(protein_change = ""), "F508del"))
})

test_that("allele finds a frameshift record from the full HGVS form", {
  # The esummary record is cut down to the two fields the match reads.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json('{"esearchresult":{"idlist":["17677"]}}'))
    }
    mock_json(paste0(
      '{"result":{"17677":{"accession":"VCV000017677",',
      '"protein_change":"Q1756fs"}}}'
    ))
  })

  res <- clinvar_classification("rs80357906", allele = "p.Gln1756ProfsTer74")

  expect_identical(res$status, "ok")
  expect_identical(biohttp::body_or_null(res)$accession, "VCV000017677")
})

test_that("a form that is not a protein change is passed through", {
  # It then matches no record.
  expect_identical(clinvar_protein_change("c.1799T>A"), "c.1799T>A")
})

test_that("a protein change is matched as a list, not as text", {
  record <- list(protein_change = "V600E, V512E, V578E")
  expect_true(clinvar_has_protein_change(record, "V512E"))
  expect_false(clinvar_has_protein_change(record, "V60"))
  expect_false(clinvar_has_protein_change(list(), "V600E"))
})

# --- A term that names one variant -------------------------------------------

# Answers esearch and esummary from stored bodies and keeps what was asked.
# `searches` maps an esearch term to a fixture, and `summaries` maps the id
# list of an esummary request to one. A request that is not in the maps stops
# the mock, so the call fails. The one exception is a quoted search of an
# HGVS name, in the Variant name field or in all fields: when it is not in
# `searches` it lists nothing, so the next search follows.
clinvar_stored_mock <- function(seen, searches, summaries) {
  function(req) {
    query <- httr2::url_parse(req$url)$query
    if (grepl("esearch", req$url, fixed = TRUE)) {
      seen$terms <- c(seen$terms, query$term)
      seen$retmax <- c(seen$retmax, query$retmax)
      quoted_name <- grepl("^\"[^\"]*\"(\\[VRNM\\])?$", query$term)
      if (quoted_name && !query$term %in% names(searches)) {
        return(mock_json('{"esearchresult":{"count":"0","idlist":[]}}'))
      }
      return(mock_json(read_fixture_text(searches[[query$term]])))
    }
    seen$ids <- c(seen$ids, query$id)
    mock_json(read_fixture_text(summaries[[query$id]]))
  }
}

test_that("an SPDI term returns the record with that SPDI", {
  # The plain text search lists KRAS G12A (VCV000045122) first for the SPDI
  # of G12D. The Canonical SPDI field lists G12D alone.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NC_000012.12:25245349:C:T\"[CSPDI]" = "clinvar_esearch_spdi_kras_g12d.json"
    ),
    summaries = c("12582" = "clinvar_esummary_12582.json")
  ))

  res <- clinvar_classification("NC_000012.12:25245349:C:T")
  out <- biohttp::body_or_null(res)

  expect_identical(res$status, "ok")
  expect_identical(out$accession, "VCV000012582")
  expect_identical(out$title, "NM_004985.5(KRAS):c.35G>A (p.Gly12Asp)")
  expect_identical(out$n_matches, 1L)
  expect_identical(seen$terms, "\"NC_000012.12:25245349:C:T\"[CSPDI]")
})

test_that("the somatic review statuses are the last columns of a lookup", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NC_000012.12:25245349:C:T\"[CSPDI]" = "clinvar_esearch_spdi_kras_g12d.json"
    ),
    summaries = c("12582" = "clinvar_esummary_12582.json")
  ))

  out <- biohttp::body_or_null(
    clinvar_classification("NC_000012.12:25245349:C:T")
  )

  expect_identical(
    names(out),
    c(
      "uid",
      "accession",
      "title",
      "significance",
      "review_status",
      "last_evaluated",
      "conditions",
      "clinical_impact",
      "oncogenicity",
      "n_matches",
      "clinical_impact_review_status",
      "oncogenicity_review_status"
    )
  )
  expect_identical(
    out$clinical_impact_review_status,
    "criteria provided, single submitter"
  )
})

test_that("an SPDI term skips a haplotype that holds the same variant", {
  # The Canonical SPDI field lists the haplotype VCV000634837 before CFTR
  # F508del itself, because the haplotype holds F508del as one of two variants.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NC_000007.14:117559590:TCTT:T\"[CSPDI]" = "clinvar_esearch_spdi_f508del.json"
    ),
    summaries = c("634837,7105" = "clinvar_esummary_f508del.json")
  ))

  out <- biohttp::body_or_null(
    clinvar_classification("NC_000007.14:117559590:TCTT:T")
  )

  expect_identical(out$accession, "VCV000007105")
  expect_identical(out$n_matches, 1L)
})

test_that("an SPDI no record has is no_data and counts the position", {
  # Four records sit at the position, and none of them is C to CC.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NC_000012.12:25245349:C:CC\"[CSPDI]" = "clinvar_esearch_spdi_miss.json",
      "NC_000012.12:25245349" = "clinvar_esearch_position_kras.json"
    ),
    summaries = c(
      "3764812,45122,12583,12582" = "clinvar_esummary_position_kras.json"
    )
  ))

  res <- clinvar_classification("NC_000012.12:25245349:C:CC")

  expect_identical(res$status, "no_data")
  expect_match(
    res$detail,
    "no record with the SPDI NC_000012.12:25245349:C:CC",
    fixed = TRUE
  )
  expect_match(res$detail, "Other records at that position: 4", fixed = TRUE)
  expect_length(seen$terms, 2)
  expect_length(seen$ids, 1)
})

test_that("a record found by the position search is checked for the SPDI", {
  # The stored bodies are the position search for KRAS codon 12. A record
  # with the SPDI is returned even when the Canonical SPDI search lists none.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NC_000012.12:25245349:C:A\"[CSPDI]" = "clinvar_esearch_spdi_miss.json",
      "NC_000012.12:25245349" = "clinvar_esearch_position_kras.json"
    ),
    summaries = c(
      "3764812,45122,12583,12582" = "clinvar_esummary_position_kras.json"
    )
  ))

  out <- biohttp::body_or_null(
    clinvar_classification("NC_000012.12:25245349:C:A")
  )

  expect_identical(out$accession, "VCV000012583")
  expect_identical(out$n_matches, 1L)
})

test_that("an SPDI term reads every record the Canonical SPDI search lists", {
  # CYP2C19*2 (rs4244285) is part of 35 star-allele haplotypes and diplotypes.
  # The search lists those 35 first and the variant's own record,
  # VCV000016897, last.
  reset_transport()
  listed <- read_fixture("clinvar_esearch_spdi_cyp2c19.json")
  ids <- paste(unlist(listed$esearchresult$idlist), collapse = ",")
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NC_000010.11:94781858:G:A\"[CSPDI]" = "clinvar_esearch_spdi_cyp2c19.json"
    ),
    summaries = stats::setNames("clinvar_esummary_spdi_cyp2c19.json", ids)
  ))

  res <- clinvar_classification("NC_000010.11:94781858:G:A")
  out <- biohttp::body_or_null(res)

  expect_identical(res$status, "ok")
  expect_identical(out$accession, "VCV000016897")
  expect_identical(out$n_matches, 1L)
  expect_identical(seen$retmax, "500")
  expect_length(strsplit(seen$ids, ",", fixed = TRUE)[[1]], 36)
})

test_that("a diplotype listed with one variant is not the variant's record", {
  # ClinVar has no record of the variant of CYP2C19*23 alone. The diplotype
  # CYP2C19*23/*23 lists the variant once, and the record of the star allele
  # is typed "Haplotype, single variant".
  body <- read_fixture("clinvar_esummary_cyp2c19_star23.json")
  spdi <- "NC_000010.11:94775159:G:C"

  expect_false(clinvar_has_spdi(body$result[["638805"]], spdi))
  expect_true(clinvar_has_spdi(body$result[["634042"]], spdi))
})

# Answers a Canonical SPDI search with `n` UIDs and a count of `count`, and
# each esummary request with one diplotype record per UID asked for. The UID
# in `own` gets the record of the variant alone.
clinvar_long_list_mock <- function(seen, n, count = n, own = NULL) {
  spdi <- "NC_000010.11:94781858:G:A"
  function(req) {
    query <- httr2::url_parse(req$url)$query
    if (grepl("esearch", req$url, fixed = TRUE)) {
      seen$terms <- c(seen$terms, query$term)
      return(mock_json(jsonlite::toJSON(
        list(
          esearchresult = list(
            count = as.character(count),
            idlist = as.character(seq_len(n))
          )
        ),
        auto_unbox = TRUE
      )))
    }
    ids <- strsplit(query$id, ",", fixed = TRUE)[[1]]
    seen$asked <- c(seen$asked, length(ids))
    records <- lapply(ids, function(uid) {
      list(
        uid = uid,
        obj_type = if (identical(uid, own)) {
          "single nucleotide variant"
        } else {
          "Diplotype"
        },
        accession = sprintf("VCV%09d", as.integer(uid)),
        variation_set = list(list(
          variant_type = "single nucleotide variant",
          canonical_spdi = spdi
        ))
      )
    })
    names(records) <- ids
    mock_json(jsonlite::toJSON(list(result = records), auto_unbox = TRUE))
  }
}

test_that("summaries are asked for 200 UIDs at a time", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_long_list_mock(seen, 450, own = "450"))

  out <- biohttp::body_or_null(
    clinvar_classification("NC_000010.11:94781858:G:A")
  )

  expect_identical(out$accession, "VCV000000450")
  expect_identical(seen$asked, c(200L, 200L, 50L))
  expect_length(seen$terms, 1)
})

test_that("a Canonical SPDI list cut at the limit says so", {
  # 600 records hold the SPDI and 500 are read. The record of the variant
  # alone can be among the other 100, so the detail does not say ClinVar has
  # none.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_long_list_mock(seen, 500, count = 600))

  res <- clinvar_classification("NC_000010.11:94781858:G:A")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "600 records", fixed = TRUE)
  expect_match(res$detail, "first 500", fixed = TRUE)
  expect_false(grepl("has no record", res$detail, fixed = TRUE))
  # No position search follows.
  expect_length(seen$terms, 1)
})

test_that("an SPDI miss on an indel names the canonical form", {
  # ClinVar writes CFTR F508del as NC_000007.14:117559590:TCTT:T, with the
  # repeat spelled out. The shortest form of the deletion matches no record.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"esearchresult":{"count":"0","idlist":[]}}')
  })

  res <- clinvar_classification("NC_000007.14:117559591:TCT:")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "Other records at that position: 0", fixed = TRUE)
  expect_match(res$detail, "canonical SPDI", fixed = TRUE)
  expect_match(res$detail, "NC_000007.14:117559590:TCTT:T", fixed = TRUE)
})

test_that("the canonical form is named for an indel only", {
  expect_match(clinvar_spdi_hint("NC_000007.14:117559591:TCT:"), "whole repeat")
  expect_match(clinvar_spdi_hint("NC_000017.11:43057062::G"), "whole repeat")
  expect_identical(clinvar_spdi_hint("NC_000012.12:25245349:C:T"), "")
  expect_identical(clinvar_spdi_hint("NC_000007.14:140753335:AC:TT"), "")
})

test_that("allele applies to an SPDI term", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NC_000012.12:25245349:C:T\"[CSPDI]" = "clinvar_esearch_spdi_kras_g12d.json"
    ),
    summaries = c("12582" = "clinvar_esummary_12582.json")
  ))

  kept <- clinvar_classification("NC_000012.12:25245349:C:T", allele = "G12D")
  refused <- clinvar_classification(
    "NC_000012.12:25245349:C:T",
    allele = "p.Gly12Val"
  )

  expect_identical(biohttp::body_or_null(kept)$accession, "VCV000012582")
  expect_identical(refused$status, "no_data")
  expect_match(refused$detail, "G12V", fixed = TRUE)
})

test_that("a failed position search leaves the count out", {
  # The Canonical SPDI search has answered that no record has the SPDI. The
  # position search only counts the neighbours, so its failure does not turn
  # that answer into a failure.
  reset_transport()
  miss <- read_fixture_text("clinvar_esearch_spdi_miss.json")
  httr2::local_mocked_responses(function(req) {
    if (grepl("CSPDI", req$url, fixed = TRUE)) {
      return(mock_json(miss))
    }
    httr2::response(status_code = 500)
  })

  res <- clinvar_classification("NC_000012.12:25245349:C:CC", max_tries = 1)

  expect_identical(res$status, "no_data")
  expect_match(
    res$detail,
    "no record with the SPDI NC_000012.12:25245349:C:CC",
    fixed = TRUE
  )
  expect_false(grepl("Other records", res$detail, fixed = TRUE))
  reset_transport()
})

test_that("a failed Canonical SPDI search passes its envelope through", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 500)
  })

  res <- clinvar_classification("NC_000012.12:25245349:C:CC", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  reset_transport()
})

test_that("an SPDI is told from the other kinds of term", {
  expect_true(clinvar_is_spdi("NC_000007.14:140753335:A:T"))
  # A pure deletion or insertion has one empty allele.
  expect_true(clinvar_is_spdi("NC_000006.12:33170320:C:"))
  expect_true(clinvar_is_spdi("NC_000009.12:137813096::C"))
  expect_false(clinvar_is_spdi("rs113488022"))
  expect_false(clinvar_is_spdi("VCV000013961"))
  expect_false(clinvar_is_spdi("NM_004333.6:c.1799T>A"))
  expect_false(clinvar_is_spdi("NC_000007.14:g.140753336A>T"))
  # A chromosome name is not a sequence accession.
  expect_false(clinvar_is_spdi("7:140753336:A:T"))
})

test_that("the SPDI of a record is compared without case", {
  body <- read_fixture("clinvar_esummary_f508del.json")
  f508del <- body$result[["7105"]]
  haplotype <- body$result[["634837"]]

  expect_true(clinvar_has_spdi(f508del, "NC_000007.14:117559590:TCTT:T"))
  expect_true(clinvar_has_spdi(f508del, "nc_000007.14:117559590:tctt:t"))
  expect_false(clinvar_has_spdi(f508del, "NC_000007.14:117559590:TCTT:"))
  # The haplotype holds the SPDI, with a second variant beside it.
  expect_false(clinvar_has_spdi(haplotype, "NC_000007.14:117559590:TCTT:T"))
  expect_true(clinvar_at_position(haplotype, "NC_000007.14:117559590:TCTT:"))
  expect_false(clinvar_at_position(haplotype, "NC_000007.14:117559591:C:T"))
  expect_false(clinvar_has_spdi(list(), "NC_000007.14:117559590:TCTT:T"))
})

test_that("an HGVS term returns the record titled with that change", {
  # The stored bodies are the plain search for the HGVS name of BRAF V600E,
  # which lists L597Q and I208V before V600E.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c("NM_004333.6:c.1799T>A" = "clinvar_esearch_hgvs_v600e.json"),
    summaries = c(
      "5021198,178963,13961" = "clinvar_esummary_hgvs_v600e.json"
    )
  ))

  out <- biohttp::body_or_null(clinvar_classification("NM_004333.6:c.1799T>A"))

  expect_identical(out$accession, "VCV000013961")
  expect_identical(out$n_matches, 1L)
  # The three searches of an HGVS name, in their order.
  expect_identical(
    seen$terms,
    c(
      "\"NM_004333.6:c.1799T>A\"[VRNM]",
      "\"NM_004333.6:c.1799T>A\"",
      "NM_004333.6:c.1799T>A"
    )
  )
})

test_that("an HGVS term is searched in the Variant name field first", {
  # The plain search reads NM_000152.5:c.-32-13T>G as loose words and lists
  # 138 records. The Variant name field lists the one record ClinVar keeps
  # under that name, GAA c.-32-13T>G (VCV000004027).
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NM_000152.5:c.-32-13T>G\"[VRNM]" = "clinvar_esearch_hgvs_gaa_vrnm.json"
    ),
    summaries = c("4027" = "clinvar_esummary_4027.json")
  ))

  res <- clinvar_classification("NM_000152.5:c.-32-13T>G")
  out <- biohttp::body_or_null(res)

  expect_identical(res$status, "ok")
  expect_identical(out$accession, "VCV000004027")
  expect_identical(out$title, "NM_000152.5(GAA):c.-32-13T>G")
  expect_identical(out$n_matches, 1L)
  expect_identical(seen$terms, "\"NM_000152.5:c.-32-13T>G\"[VRNM]")
})

test_that("a name ClinVar keeps for one variant's record needs no title", {
  # ClinVar keeps NM_000492.4:c.1520_1522delTCT as a name of CFTR F508del,
  # which it titles c.1521_1523del. The Variant name field lists that record
  # and a haplotype that holds the deletion.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NM_000492.4:c.1520_1522delTCT\"[VRNM]" = "clinvar_esearch_hgvs_f508del_synonym_vrnm.json"
    ),
    summaries = c("634837,7105" = "clinvar_esummary_f508del.json")
  ))

  res <- clinvar_classification("NM_000492.4:c.1520_1522delTCT")
  out <- biohttp::body_or_null(res)

  expect_identical(res$status, "ok")
  expect_identical(out$accession, "VCV000007105")
  expect_identical(out$title, "NM_000492.3(CFTR):c.1521_1523del (p.Phe508del)")
  expect_identical(out$n_matches, 1L)
  expect_length(seen$terms, 1)
})

test_that("a record that only mentions the name is not returned", {
  # ClinVar has no record of ATP7B c.51+1G>T. The phrase in all fields lists
  # VCV000995999, a record of c.2953del: a submitter's comment on it mentions
  # the other variant. The Variant name field and the plain search list
  # nothing.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NM_000053.4:c.51+1G>T\"[VRNM]" = "clinvar_esearch_hgvs_atp7b_vrnm_miss.json",
      "\"NM_000053.4:c.51+1G>T\"" = "clinvar_esearch_hgvs_atp7b_quoted.json",
      "NM_000053.4:c.51+1G>T" = "clinvar_esearch_hgvs_atp7b_plain.json"
    ),
    summaries = c("995999" = "clinvar_esummary_995999.json")
  ))

  res <- clinvar_classification("NM_000053.4:c.51+1G>T")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "no record under the name", fixed = TRUE)
  expect_match(
    res$detail,
    "NM_000053.4(ATP7B):c.2953del (p.Cys985fs)",
    fixed = TRUE
  )
  expect_length(seen$terms, 3)

  # The protein change of the record that mentions the name does not make it
  # the record of the name.
  with_allele <- clinvar_classification(
    "NM_000053.4:c.51+1G>T",
    allele = "p.Cys985fs"
  )
  expect_identical(with_allele$status, "no_data")
})

test_that("a phrase list is read by its titles", {
  # NM_000520.5 is an older version, so the Variant name field lists nothing.
  # The phrase lists two records titled on NM_000520.6: c.736G>A, which
  # mentions the name, and HEXA c.1444G>A itself (VCV000003892).
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NM_000520.5:c.1444G>A\"" = "clinvar_esearch_hgvs_hexa_old_quoted.json"
    ),
    summaries = c("553250,3892" = "clinvar_esummary_hgvs_hexa.json")
  ))

  out <- biohttp::body_or_null(clinvar_classification("NM_000520.5:c.1444G>A"))

  expect_identical(out$accession, "VCV000003892")
  expect_identical(out$n_matches, 1L)
  expect_length(seen$terms, 2)
})

test_that("a g. name of a mitochondrial variant matches its m. title", {
  # ClinVar titles the variant NC_012920.1(MT-TL1):m.3243A>G and keeps no
  # g. name for it. On the mitochondrial genome m. and g. number the same
  # bases, so the phrase hit is the record of the name.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NC_012920.1:g.3243A>G\"" = "clinvar_esearch_hgvs_mt_g_quoted.json"
    ),
    summaries = c("9589" = "clinvar_esummary_9589.json")
  ))

  out <- biohttp::body_or_null(clinvar_classification("NC_012920.1:g.3243A>G"))

  expect_identical(out$accession, "VCV000009589")
  expect_identical(out$title, "NC_012920.1(MT-TL1):m.3243A>G")
})

test_that("allele is checked on the record titled with an older-version name", {
  # The phrase NM_004333.4:c.1799T>A lists BRAF V600E, titled with the name
  # on NM_004333.6. It is the record of the name, so an allele it does not
  # have is reported as that, and the record is not called a mention.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NM_004333.4:c.1799T>A\"" = "clinvar_esearch_hgvs_braf_old_quoted.json"
    ),
    summaries = c("13961" = "clinvar_esummary_13961.json")
  ))

  other <- clinvar_classification("NM_004333.4:c.1799T>A", allele = "V600K")
  same <- clinvar_classification("NM_004333.4:c.1799T>A", allele = "V600E")

  expect_identical(other$status, "no_data")
  expect_identical(
    other$detail,
    "no ClinVar record for NM_004333.4:c.1799T>A has the protein change V600K"
  )
  expect_identical(biohttp::body_or_null(same)$accession, "VCV000013961")
})

test_that("a phrase esearch breaks up is not used as a list", {
  # esearch cuts the quoted name of this haplotype at its inner brackets and
  # searches the word "12" in all fields, which 1,686,425 records hold. The
  # 20 it lists are the newest records of ClinVar. They are not summarised,
  # and the answer is the one of the plain search, which lists nothing.
  reset_transport()
  seen <- new.env()
  term <- "NM_000492.4:c.[350G>A;1210-12[5]]"
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = stats::setNames(
      c(
        "clinvar_esearch_hgvs_nested_quoted.json",
        "clinvar_esearch_hgvs_nested_plain.json"
      ),
      c(paste0("\"", term, "\""), term)
    ),
    summaries = character()
  ))

  res <- clinvar_classification(term)

  expect_identical(res$status, "no_data")
  expect_identical(res$detail, paste0("no ClinVar record for ", term))
  expect_length(seen$terms, 3)
  expect_null(seen$ids)
})

test_that("mentions are named only from a phrase list read in full", {
  # 30 records hold the phrase and 2 are read. The record of the name can be
  # among the other 28, so the two read are not called the mentions.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    query <- httr2::url_parse(req$url)$query
    if (grepl("esearch", req$url, fixed = TRUE)) {
      listed <- if (grepl("^\"[^\"]*\"$", query$term)) {
        paste0(
          '{"esearchresult":{"count":"30","idlist":["1","2"],',
          '"querytranslation":"\\"x\\"[All Fields]"}}'
        )
      } else {
        '{"esearchresult":{"count":"0","idlist":[]}}'
      }
      return(mock_json(listed))
    }
    mock_json(paste0(
      '{"result":{',
      '"1":{"accession":"VCV000000001","title":"NM_1.1(G):c.5A>C (p.Lys2Thr)"},',
      '"2":{"accession":"VCV000000002","title":"NM_1.1(G):c.6A>C (p.Lys2Asn)"}',
      "}}"
    ))
  })

  res <- clinvar_classification("NM_1.1:c.7A>C")

  expect_identical(res$status, "no_data")
  expect_identical(res$detail, "no ClinVar record for NM_1.1:c.7A>C")
})

test_that("a Variant name list is read in full", {
  # ClinVar keeps NM_000769.4:c.681G>A as a name of 36 records: 35 CYP2C19
  # star-allele haplotypes and diplotypes, and the variant's own record,
  # VCV000016897, which is listed last.
  reset_transport()
  listed <- read_fixture("clinvar_esearch_hgvs_cyp2c19_vrnm.json")
  ids <- paste(unlist(listed$esearchresult$idlist), collapse = ",")
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NM_000769.4:c.681G>A\"[VRNM]" = "clinvar_esearch_hgvs_cyp2c19_vrnm.json"
    ),
    summaries = stats::setNames("clinvar_esummary_spdi_cyp2c19.json", ids)
  ))

  out <- biohttp::body_or_null(clinvar_classification("NM_000769.4:c.681G>A"))

  expect_identical(out$accession, "VCV000016897")
  expect_identical(out$n_matches, 1L)
  expect_identical(seen$retmax, "500")
  expect_length(seen$terms, 1)
})

test_that("a name with its bases spelled out is searched without them too", {
  # ClinVar keeps NC_000013.11:g.32340301del as a name of BRCA2 c.5946del,
  # and no name with the deleted base written after del.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NC_000013.11:g.32340301delT\"[VRNM]" = "clinvar_esearch_hgvs_brca2_bases_vrnm_miss.json",
      "\"NC_000013.11:g.32340301del\"[VRNM]" = "clinvar_esearch_hgvs_brca2_short_vrnm.json"
    ),
    summaries = c("9325" = "clinvar_esummary_9325.json")
  ))

  out <- biohttp::body_or_null(
    clinvar_classification("NC_000013.11:g.32340301delT")
  )

  expect_identical(out$accession, "VCV000009325")
  expect_identical(
    seen$terms,
    c(
      "\"NC_000013.11:g.32340301delT\"[VRNM]",
      "\"NC_000013.11:g.32340301del\"[VRNM]"
    )
  )
})

test_that("the short form of a phrase drops the bases after del and dup", {
  short <- function(x) clinvar_hgvs_phrase(x, short = TRUE)
  expect_identical(
    short("NC_000007.14:g.117559592_117559594delCTT"),
    "\"NC_000007.14:g.117559592_117559594del\""
  )
  expect_identical(
    short("NM_007294.4:c.5266dupC"),
    "\"NM_007294.4:c.5266dup\""
  )
  expect_identical(
    short("NM_004333.6:c.1798_1799delGTinsAA"),
    "\"NM_004333.6:c.1798_1799delinsAA\""
  )
  # A name with no such bases has one form.
  expect_identical(
    short("NM_004333.6:c.1799T>A"),
    clinvar_hgvs_phrase("NM_004333.6:c.1799T>A")
  )
})

test_that("a phrase hit titled on another transcript is not returned", {
  # NM_033360.2:c.35G>A is KRAS G12D on an older version of the other KRAS
  # transcript. The phrase lists VCV000012582, titled on NM_004985.5, and a
  # title on another transcript cannot show that the record is the name's
  # own. The plain search lists nothing.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NM_033360.2:c.35G>A\"" = "clinvar_esearch_hgvs_kras_old_quoted.json",
      "NM_033360.2:c.35G>A" = "clinvar_esearch_hgvs_kras_old_plain.json"
    ),
    summaries = c("12582" = "clinvar_esummary_12582.json")
  ))

  res <- clinvar_classification("NM_033360.2:c.35G>A")

  expect_identical(res$status, "no_data")
  expect_match(
    res$detail,
    "NM_004985.5(KRAS):c.35G>A (p.Gly12Asp)",
    fixed = TRUE
  )
})

test_that("the one-record rule needs the Variant name field in the search", {
  # A field tag esearch does not know is read as all fields, with no error.
  # The translation of the query shows which field was searched.
  reset_transport()
  body <- read_fixture_text("clinvar_esummary_f508del.json")
  httr2::local_mocked_responses(function(req) {
    query <- httr2::url_parse(req$url)$query
    if (grepl("esearch", req$url, fixed = TRUE)) {
      listed <- if (grepl("^\"", query$term)) {
        paste0(
          '{"esearchresult":{"count":"2","idlist":["634837","7105"],',
          '"querytranslation":"\\"x\\"[All Fields]"}}'
        )
      } else {
        '{"esearchresult":{"count":"0","idlist":[]}}'
      }
      return(mock_json(listed))
    }
    mock_json(body)
  })

  res <- clinvar_classification("NM_000492.4:c.1520_1522delTCT")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "The name appears in the text of", fixed = TRUE)
  expect_match(res$detail, "c.1521_1523del", fixed = TRUE)
})

test_that("a plain list is read by its titles", {
  # The F508del record and its haplotype, listed by the plain search. A
  # record there holds the words of the name and may be another change, so
  # the title decides.
  reset_transport()
  body <- read_fixture_text("clinvar_esummary_f508del.json")
  httr2::local_mocked_responses(function(req) {
    query <- httr2::url_parse(req$url)$query
    if (grepl("esearch", req$url, fixed = TRUE)) {
      listed <- if (grepl("^\"", query$term)) {
        '{"esearchresult":{"count":"0","idlist":[]}}'
      } else {
        '{"esearchresult":{"count":"2","idlist":["634837","7105"]}}'
      }
      return(mock_json(listed))
    }
    mock_json(body)
  })

  res <- clinvar_classification("NM_000492.4:c.1520_1522delTCT")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "c.1521_1523del", fixed = TRUE)
})

test_that("one variant's record is told from a haplotype or diplotype", {
  f508del <- read_fixture("clinvar_esummary_f508del.json")$result
  star23 <- read_fixture("clinvar_esummary_cyp2c19_star23.json")$result

  expect_true(clinvar_is_single_variant(f508del[["7105"]]))
  expect_false(clinvar_is_single_variant(f508del[["634837"]]))
  # A diplotype that lists its variant once, and a star allele of one variant.
  expect_false(clinvar_is_single_variant(star23[["638805"]]))
  expect_true(clinvar_is_single_variant(star23[["634042"]]))
  expect_false(clinvar_is_single_variant(list()))
})

test_that("an older transcript version finds the record by the phrase", {
  # The Variant name field holds no name on NM_000546.5. The phrase
  # NM_000546.5:c.215C>G in all fields lists TP53 P72R, titled c.215C>G on
  # NM_000546.6. The plain search for the name lists another record, the
  # delins c.215_216delinsGT.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NM_000546.5:c.215C>G\"" = "clinvar_esearch_hgvs_tp53_old_version_quoted.json"
    ),
    summaries = c("12351" = "clinvar_esummary_12351.json")
  ))

  out <- biohttp::body_or_null(clinvar_classification("NM_000546.5:c.215C>G"))

  expect_identical(out$accession, "VCV000012351")
  expect_identical(out$title, "NM_000546.6(TP53):c.215C>G (p.Pro72Arg)")
  expect_identical(out$n_matches, 1L)
})

test_that("the plain search follows when the quoted ones list nothing", {
  # No record holds the phrase NM_000059.3:c.5946_5949del. The plain search
  # lists the record, titled on NM_000059.4.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "\"NM_000059.3:c.5946_5949del\"" = "clinvar_esearch_hgvs_brca2_quoted_miss.json",
      "NM_000059.3:c.5946_5949del" = "clinvar_esearch_hgvs_brca2_plain.json"
    ),
    summaries = c("51969" = "clinvar_esummary_51969.json")
  ))

  out <- biohttp::body_or_null(
    clinvar_classification("NM_000059.3:c.5946_5949del")
  )

  expect_identical(out$accession, "VCV000051969")
  expect_identical(
    seen$terms,
    c(
      "\"NM_000059.3:c.5946_5949del\"[VRNM]",
      "\"NM_000059.3:c.5946_5949del\"",
      "NM_000059.3:c.5946_5949del"
    )
  )
  expect_length(seen$ids, 1)
})

test_that("the phrase searched is the name alone", {
  # The gene in brackets and a protein change are not part of the name, and
  # the phrase takes no quotes from the term.
  expect_identical(
    clinvar_hgvs_phrase("NM_000546.6(TP53):c.743G>A (p.Arg248Gln)"),
    "\"NM_000546.6:c.743G>A\""
  )
  expect_identical(
    clinvar_hgvs_phrase("NM_000546.6:c.524G>A(p.Arg175His)"),
    "\"NM_000546.6:c.524G>A\""
  )
  expect_identical(
    clinvar_hgvs_phrase(" NM_007294.4:c.5266dupC "),
    "\"NM_007294.4:c.5266dupC\""
  )
  expect_identical(
    clinvar_hgvs_phrase("\"NM_004333.6:c.1799T>A\""),
    "\"NM_004333.6:c.1799T>A\""
  )
  expect_null(clinvar_hgvs_phrase("rs113488022"))
  expect_null(clinvar_hgvs_phrase("NC_000007.14:140753335:A:T"))
})

# Fails the esearch request number `fail` with HTTP 500 and answers every
# other search with an empty list. Keeps the search terms and the URL of the
# request that failed.
clinvar_failing_search_mock <- function(seen, fail) {
  function(req) {
    query <- httr2::url_parse(req$url)$query
    if (grepl("esearch", req$url, fixed = TRUE)) {
      seen$terms <- c(seen$terms, query$term)
      if (length(seen$terms) == fail) {
        seen$failed <- req$url
        return(httr2::response(status_code = 500))
      }
      return(mock_json('{"esearchresult":{"count":"0","idlist":[]}}'))
    }
    seen$summaries <- c(seen$summaries, req$url)
    mock_json("{}")
  }
}

test_that("a failed Variant name search passes its envelope through", {
  # The later searches would be answered, and none of them is made.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_failing_search_mock(seen, fail = 1))

  res <- clinvar_classification("NM_004333.6:c.1799T>A", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(seen$terms, "\"NM_004333.6:c.1799T>A\"[VRNM]")
  expect_match(seen$failed, "esearch.fcgi", fixed = TRUE)
  expect_match(utils::URLdecode(seen$failed), "[VRNM]", fixed = TRUE)
  reset_transport()
})

test_that("a failed phrase search passes its envelope through", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_failing_search_mock(seen, fail = 2))

  res <- clinvar_classification("NM_004333.6:c.1799T>A", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(
    seen$terms,
    c("\"NM_004333.6:c.1799T>A\"[VRNM]", "\"NM_004333.6:c.1799T>A\"")
  )
  expect_false(grepl("VRNM", utils::URLdecode(seen$failed), fixed = TRUE))
  reset_transport()
})

test_that("a failed plain search passes its envelope through", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_failing_search_mock(seen, fail = 3))

  res <- clinvar_classification("NM_004333.6:c.1799T>A", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(
    seen$terms,
    c(
      "\"NM_004333.6:c.1799T>A\"[VRNM]",
      "\"NM_004333.6:c.1799T>A\"",
      "NM_004333.6:c.1799T>A"
    )
  )
  expect_false(grepl("%22", seen$failed, fixed = TRUE))
  reset_transport()
})

test_that("a summary that answers 200 with an error is a failed lookup", {
  # esummary reports a bad UID list in the body with HTTP 200: an `error`
  # beside an empty `result`, or an `esummaryresult` with no `result` at all.
  for (name in c(
    "clinvar_esummary_error_invalid_uid.json",
    "clinvar_esummary_error_empty.json"
  )) {
    reset_transport()
    body <- read_fixture_text(name)
    httr2::local_mocked_responses(function(req) {
      if (grepl("esearch", req$url, fixed = TRUE)) {
        return(mock_json('{"esearchresult":{"count":"1","idlist":["13961"]}}'))
      }
      mock_json(body)
    })

    res <- clinvar_classification("rs113488022")

    expect_identical(res$status, "error")
    expect_match(res$detail, "ClinVar summary failed", fixed = TRUE)
  }
  expect_match(res$detail, "Empty id list", fixed = TRUE)
})

test_that("a search that answers 200 with an error is a failed search", {
  # esearch reports some failures in the body, under ERROR, with HTTP 200.
  # Read as a list it would be an empty one, and the next search would run.
  reset_transport()
  body <- read_fixture_text("clinvar_esearch_error.json")
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json(body)
  })

  hgvs <- clinvar_classification("NM_004333.6:c.1799T>A")
  rsid <- clinvar_classification("rs113488022")

  expect_identical(hgvs$status, "error")
  expect_match(hgvs$detail, "retmax is not a positive number", fixed = TRUE)
  expect_identical(rsid$status, "error")
  # One request for each lookup.
  expect_identical(calls, 2L)
})

test_that("an HGVS term on another transcript keeps the first record", {
  # The stored bodies are the plain search for NM_001354609.2:c.1799T>A.
  # NM_001354609.2 is a BRAF transcript no record is titled with, so the
  # change cannot be placed. The first record is returned, and n_matches says
  # the term matched three.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "NM_001354609.2:c.1799T>A" = "clinvar_esearch_hgvs_other_transcript.json"
    ),
    summaries = c(
      "5021198,178963,13961" = "clinvar_esummary_hgvs_v600e.json"
    )
  ))

  out <- biohttp::body_or_null(
    clinvar_classification("NM_001354609.2:c.1799T>A")
  )

  expect_identical(out$accession, "VCV005021198")
  expect_identical(out$n_matches, 3L)
})

test_that("an HGVS term two records are titled with keeps the first", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json('{"esearchresult":{"count":"2","idlist":["1","2"]}}'))
    }
    mock_json(paste0(
      '{"result":{',
      '"1":{"accession":"VCV000000001","title":"NM_1.1(G):c.5A>C (p.Lys2Thr)"},',
      '"2":{"accession":"VCV000000002","title":"NM_1.2(G):c.5A>C (p.Lys2Thr)"}',
      "}}"
    ))
  })

  out <- biohttp::body_or_null(clinvar_classification("NM_1.2:c.5A>C"))

  expect_identical(out$accession, "VCV000000001")
  expect_identical(out$n_matches, 2L)
})

test_that("an HGVS term whose listed records have other changes is no_data", {
  # ClinVar lists two records for NM_001048174.2:c.452C>G. Both are titled
  # on that transcript, as c.536C>G and c.410C>G.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "NM_001048174.2:c.452C>G" = "clinvar_esearch_hgvs_mutyh_plain.json"
    ),
    summaries = c("4113767,4113694" = "clinvar_esummary_hgvs_mutyh.json")
  ))

  res <- clinvar_classification("NM_001048174.2:c.452C>G")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "c.536C>G", fixed = TRUE)
  expect_match(res$detail, "c.410C>G", fixed = TRUE)
  # The titles are on the version of the term.
  expect_false(grepl("try the term", res$detail, fixed = TRUE))
})

test_that("the detail names the version ClinVar titles a record with", {
  # VCV000237944 is titled on NM_000546.6.
  record <- read_fixture("clinvar_esummary_237944.json")$result[["237944"]]
  detail <- clinvar_other_change_detail("NM_000546.5:c.215C>G", list(record))

  expect_match(detail, "c.215_216delinsGT", fixed = TRUE)
  expect_match(detail, "NM_000546.6, so try the term", fixed = TRUE)
})

test_that("an HGVS term is not refused over a title in repeat notation", {
  # ClinVar titles MLH1 p.Lys618del as a repeat, c.1846AAG[2], and the same
  # deletion is also written c.1852_1854del. The two cannot be compared as
  # text, so the record listed is returned.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c(
      "NM_000249.4:c.1852_1854del" = "clinvar_esearch_hgvs_mlh1_repeat.json"
    ),
    summaries = c("17080" = "clinvar_esummary_17080.json")
  ))

  res <- clinvar_classification("NM_000249.4:c.1852_1854del")
  out <- biohttp::body_or_null(res)

  expect_identical(res$status, "ok")
  expect_identical(out$accession, "VCV000017080")
  expect_identical(out$title, "NM_000249.4(MLH1):c.1846AAG[2] (p.Lys618del)")
  expect_identical(out$n_matches, 1L)
})

test_that("a title is comparable on the term's accession, repeats left out", {
  name <- clinvar_hgvs_name("NM_000249.4:c.1852_1854del")
  repeat_titled <- read_fixture("clinvar_esummary_17080.json")$result[["17080"]]

  expect_false(clinvar_title_comparable(repeat_titled, name))
  expect_true(clinvar_title_comparable(
    list(title = "NM_000249.3(MLH1):c.350C>T (p.Thr117Met)"),
    name
  ))
  # Another accession, and no title at all.
  expect_false(clinvar_title_comparable(
    list(title = "NM_000179.3(MSH6):c.3261dup (p.Phe1088fs)"),
    name
  ))
  expect_false(clinvar_title_comparable(list(), name))
})

test_that("an HGVS term with one record on another accession returns it", {
  # NM_001374258.1:c.1919T>A is BRAF V600E on another transcript. The title
  # is on NM_004333.6, so the change in it cannot be compared.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json('{"esearchresult":{"count":"1","idlist":["13961"]}}'))
    }
    mock_json(paste0(
      '{"result":{"13961":{"accession":"VCV000013961",',
      '"title":"NM_004333.6(BRAF):c.1799T>A (p.Val600Glu)"}}}'
    ))
  })

  out <- biohttp::body_or_null(
    clinvar_classification("NM_001374258.1:c.1919T>A")
  )

  expect_identical(out$accession, "VCV000013961")
  expect_identical(out$n_matches, 1L)
})

test_that("an HGVS term is not refused on a list that was cut", {
  # 25 records match and 2 are read. The record with the change can be among
  # the other 23, so the first record is returned and n_matches says 25.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json('{"esearchresult":{"count":"25","idlist":["1","2"]}}'))
    }
    mock_json(paste0(
      '{"result":{',
      '"1":{"accession":"VCV000000001","title":"NM_1.1(G):c.5A>C (p.Lys2Thr)"},',
      '"2":{"accession":"VCV000000002","title":"NM_1.1(G):c.6A>C (p.Lys2Asn)"}',
      "}}"
    ))
  })

  out <- biohttp::body_or_null(clinvar_classification("NM_1.1:c.7A>C"))

  expect_identical(out$accession, "VCV000000001")
  expect_identical(out$n_matches, 25L)
})

test_that("allele is applied before the HGVS name", {
  # Three records are listed. `allele` leaves BRAF I208V, and its title is
  # another change on the transcript of the term, so nothing is returned.
  # The detail names the one record that was left.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(clinvar_stored_mock(
    seen,
    searches = c("NM_004333.6:c.1799T>A" = "clinvar_esearch_hgvs_v600e.json"),
    summaries = c(
      "5021198,178963,13961" = "clinvar_esummary_hgvs_v600e.json"
    )
  ))

  agrees <- clinvar_classification("NM_004333.6:c.1799T>A", allele = "V600E")
  disagrees <- clinvar_classification("NM_004333.6:c.1799T>A", allele = "I208V")

  expect_identical(biohttp::body_or_null(agrees)$accession, "VCV000013961")
  expect_identical(disagrees$status, "no_data")
  expect_match(disagrees$detail, "c.622A>G", fixed = TRUE)
  expect_false(grepl("c.1790T>A", disagrees$detail, fixed = TRUE))
  # The title is on the version of the term, so no other version is named.
  expect_false(grepl("try the term", disagrees$detail, fixed = TRUE))
})

test_that("an HGVS name is read into an accession and a change", {
  expect_identical(
    clinvar_hgvs_name("NM_004333.6:c.1799T>A"),
    c(accession = "nm_004333", change = "c.1799t>a")
  )
  # The gene in brackets and the protein change are left out.
  expect_identical(
    clinvar_hgvs_name("NM_004333.6(BRAF):c.1799T>A (p.Val600Glu)"),
    c(accession = "nm_004333", change = "c.1799t>a")
  )
  # Bases written after del or dup are dropped, and delins keeps its bases.
  expect_identical(
    clinvar_hgvs_name("NM_000492.4:c.1521_1523delCTT")[["change"]],
    "c.1521_1523del"
  )
  expect_identical(
    clinvar_hgvs_name("NM_007294.4:c.5266dupC")[["change"]],
    "c.5266dup"
  )
  expect_identical(
    clinvar_hgvs_name("NM_004333.6:c.1798_1799delinsAA")[["change"]],
    "c.1798_1799delinsaa"
  )
  # The deleted bases of a delins are dropped too.
  expect_identical(
    clinvar_hgvs_name("NM_004333.6:c.1798_1799delGTinsAA")[["change"]],
    "c.1798_1799delinsaa"
  )
  # A mitochondrial change reads as the genomic one, which it is.
  expect_identical(
    clinvar_hgvs_name("NC_012920.1:m.3243A>G"),
    c(accession = "nc_012920", change = "g.3243a>g")
  )
  expect_identical(
    clinvar_hgvs_name("NC_012920.1:g.3243A>G"),
    clinvar_hgvs_name("NC_012920.1(MT-TL1):m.3243A>G")
  )
  # The protein change can follow with no space.
  expect_identical(
    clinvar_hgvs_name("NM_000546.6:c.524G>A(p.Arg175His)"),
    c(accession = "nm_000546", change = "c.524g>a")
  )
  # A repeat count stays in the change.
  expect_identical(
    clinvar_hgvs_name("NM_000249.4(MLH1):c.1846AAG[2] (p.Lys618del)")[[
      "change"
    ]],
    "c.1846aag[2]"
  )
  expect_null(clinvar_hgvs_name("rs113488022"))
  expect_null(clinvar_hgvs_name("VCV000013961"))
  expect_null(clinvar_hgvs_name("NC_000007.14:140753335:A:T"))
})

test_that("a record is matched on its title with the version dropped", {
  # ClinVar titles CFTR F508del with NM_000492.3, and the current transcript
  # is NM_000492.4.
  body <- read_fixture("clinvar_esummary_f508del.json")
  name <- clinvar_hgvs_name("NM_000492.4:c.1521_1523del")

  expect_true(clinvar_has_hgvs(body$result[["7105"]], name))
  # The haplotype holds the deletion, and its title names both variants.
  expect_false(clinvar_has_hgvs(body$result[["634837"]], name))
  expect_false(clinvar_has_hgvs(
    body$result[["7105"]],
    clinvar_hgvs_name("NM_001374258.1:c.1521_1523del")
  ))
  expect_false(clinvar_has_hgvs(list(), name))
})

# --- Dates -------------------------------------------------------------------

test_that("last_evaluated is NA where ClinVar sends its empty date", {
  # ClinVar writes "1/01/01 00:00" for a classification a record does not
  # have. BRAF L597Q (VCV005021198) has no germline classification.
  body <- read_fixture("clinvar_esummary_hgvs_v600e.json")

  somatic_only <- clinvar_parse_record(body$result[["5021198"]], "5021198")
  expect_true(is.na(somatic_only$significance))
  expect_identical(somatic_only$last_evaluated, NA_character_)

  dated <- clinvar_parse_record(body$result[["13961"]], "13961")
  expect_identical(dated$last_evaluated, "2026/03/11 00:00")
})

# --- The NCBI API key --------------------------------------------------------

test_that("the key is sent on both requests when one is configured", {
  # E-utilities takes it in the query string; there is no header form.
  reset_transport()
  withr::local_envvar(NCBI_API_KEY = "SECRET123")
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json('{"esearchresult":{"idlist":["40389"]}}'))
    }
    mock_json('{"result":{"40389":{"accession":"VCV000040389"}}}')
  })

  clinvar_classification("rs113488022")

  expect_length(urls, 2)
  expect_true(all(grepl("api_key=SECRET123", urls, fixed = TRUE)))
})

test_that("no key configured sends no api_key at all", {
  # An empty api_key= is not the same as omitting it.
  reset_transport()
  withr::local_envvar(NCBI_API_KEY = "")
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"esearchresult":{"idlist":[]}}')
  })

  clinvar_classification("rs113488022")

  expect_false(grepl("api_key", url, fixed = TRUE))
})

test_that("the key does not partition the cache", {
  # A rate-limit credential does not change the answer, so a call made with one
  # has to be served from an entry warmed without one. Otherwise configuring or
  # rotating a key discards everything already fetched.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"esearchresult":{"idlist":[]}}')
  })

  withr::with_envvar(c(NCBI_API_KEY = ""), clinvar_classification("rs1"))
  withr::with_envvar(
    c(NCBI_API_KEY = "SECRET123"),
    clinvar_classification("rs1")
  )

  expect_identical(calls, 1L)
})

test_that("a transport failure does not report the key back", {
  reset_transport()
  withr::local_envvar(NCBI_API_KEY = "SECRET123")
  httr2::local_mocked_responses(function(req) {
    stop("Could not resolve host: eutils.ncbi.nlm.nih.gov/?api_key=SECRET123")
  })

  res <- clinvar_classification("rs113488022")

  expect_false(isTRUE(res$ok))
  expect_false(grepl("SECRET123", res$detail, fixed = TRUE))
})

# --- The default throttle ----------------------------------------------------

test_that("the default throttle follows the documented rate for the key", {
  withr::with_envvar(c(NCBI_API_KEY = ""), {
    expect_identical(clinvar_throttle(), list(capacity = 3, fill_time_s = 1))
  })
  withr::with_envvar(c(NCBI_API_KEY = "SECRET123"), {
    expect_identical(clinvar_throttle(), list(capacity = 10, fill_time_s = 1))
  })
})

test_that("both requests are throttled by default", {
  # Without a throttle a loop over variants runs straight into the E-utilities
  # limit and reads as a flaky service instead of as a client sending too
  # fast. The default is supplied so a caller does not have to know that.
  reset_transport()
  withr::local_envvar(NCBI_API_KEY = "")
  realms <- character()
  httr2::local_mocked_responses(function(req) {
    realms <<- c(realms, req$policies$throttle_realm %||% NA_character_)
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json('{"esearchresult":{"idlist":["40389"]}}'))
    }
    mock_json('{"result":{"40389":{"accession":"VCV000040389"}}}')
  })

  clinvar_classification("rs113488022")

  expect_length(realms, 2)
  expect_false(anyNA(realms))
})

test_that("a caller can still supply its own throttle", {
  reset_transport()
  realm <- NULL
  httr2::local_mocked_responses(function(req) {
    realm <<- req$policies$throttle_realm
    mock_json('{"esearchresult":{"idlist":[]}}')
  })

  clinvar_classification(
    "rs113488022",
    throttle = list(capacity = 1, fill_time_s = 1, realm = "mine")
  )

  expect_identical(realm, "mine")
})

# --- Identifying the caller --------------------------------------------------

test_that("tool and email are sent when the identity is configured", {
  reset_transport()
  withr::local_envvar(
    BIOHTTP_CALLER_IDENTITY = "myapp",
    BIOHTTP_CONTACT_EMAIL = "dev@example.org"
  )
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("esearch", req$url, fixed = TRUE)) {
      return(mock_json('{"esearchresult":{"idlist":["40389"]}}'))
    }
    mock_json('{"result":{"40389":{"accession":"VCV000040389"}}}')
  })

  clinvar_classification("rs113488022")

  expect_length(urls, 2)
  expect_true(all(grepl("tool=myapp", urls, fixed = TRUE)))
  expect_true(all(grepl("email=dev%40example.org", urls, fixed = TRUE)))
})

test_that("a blank identity sends neither parameter", {
  # An empty tool= is not the same as omitting it.
  reset_transport()
  withr::local_envvar(BIOHTTP_CALLER_IDENTITY = "", BIOHTTP_CONTACT_EMAIL = "")
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"esearchresult":{"idlist":[]}}')
  })

  clinvar_classification("rs113488022")

  expect_false(grepl("tool=", url, fixed = TRUE))
  expect_false(grepl("email=", url, fixed = TRUE))
})

test_that("one half of the identity is sent without the other", {
  withr::with_envvar(
    c(BIOHTTP_CALLER_IDENTITY = "myapp", BIOHTTP_CONTACT_EMAIL = ""),
    expect_identical(clinvar_identity_query(), list(tool = "myapp"))
  )
  withr::with_envvar(
    c(BIOHTTP_CALLER_IDENTITY = "", BIOHTTP_CONTACT_EMAIL = "a@b.org"),
    expect_identical(clinvar_identity_query(), list(email = "a@b.org"))
  )
})
