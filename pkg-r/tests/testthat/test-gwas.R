# The fixtures are live v2 answers, recorded on 2026-12-15:
#
# - gwas_rs7903146.json: rs_id=rs7903146, page 17 of 18, size 20, unsorted.
#   The oldest associations, so odds ratios, "?" alleles, "NR" and "[NR]".
# - gwas_rs429358.json: rs_id=rs429358, sorted by p_value, size 20, trimmed
#   to the first 4 records. Every one has p_value 0.
# - gwas_nf1.json: mapped_gene=NF1, sorted by p_value, size 5.
# - gwas_empty.json: rs_id=rs999999999999, the empty answer.
# - gwas_rs10484554.json: rs_id=rs10484554, sorted by p_value, size 25,
#   recorded on 2026-12-23 and trimmed to association 35614257, an
#   interaction of two SNPs.

# --- The parser on the recorded pages ----------------------------------------

test_that("the rs7903146 page parses into one row per association", {
  body <- read_fixture("gwas_rs7903146.json")
  out <- gwas_parse_associations(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), length(body$`_embedded`$associations))
  expect_identical(out$association_id[3], "15523")
  expect_identical(out$rsid[3], "rs7903146")
  expect_identical(out$risk_allele[3], "T")
  expect_identical(out$p_value[3], 2e-51)
  expect_identical(out$trait[3], "Type 2 diabetes")
  expect_identical(out$efo_id[3], "MONDO_0005148")
  expect_identical(out$efo_trait[3], "type 2 diabetes mellitus")
  expect_identical(out$mapped_genes[3], "TCF7L2")
  expect_identical(out$location[3], "10:112998590")
  expect_identical(out$study_accession[3], "GCST000712")
  expect_identical(out$pubmed_id[3], "20581827")
  expect_identical(out$first_author[3], "Voight BF")
})

test_that("a gene page lists every gene a variant maps to", {
  out <- gwas_parse_associations(read_fixture("gwas_nf1.json"))

  expect_identical(nrow(out), 5L)
  expect_true(all(grepl("NF1", out$mapped_genes)))
  expect_identical(out$mapped_genes[2], "NF1; OMG")
})

# --- Trap: the response is HAL, not the shape in the spec --------------------

test_that("the associations are read from _embedded, not content", {
  # The OpenAPI spec describes a page as content, links and page. The live
  # service sends _embedded.associations, _links and page. A parser reading
  # content finds nothing and reports every variant as having no associations.
  body <- read_fixture("gwas_rs7903146.json")

  expect_null(body$content)
  expect_true(length(body$`_embedded`$associations) > 0)
  expect_identical(
    nrow(gwas_parse_associations(body)),
    length(body$`_embedded`$associations)
  )
  expect_null(gwas_parse_associations(list(
    content = body$`_embedded`$associations
  )))
})

test_that("the empty answer has no _embedded key and parses to NULL", {
  body <- read_fixture("gwas_empty.json")

  expect_null(body$`_embedded`)
  expect_identical(body$page$totalElements, 0L)
  expect_null(gwas_parse_associations(body))
  expect_null(gwas_parse_associations(list()))
  expect_null(gwas_parse_associations(NULL))
})

test_that("a record with no association id is dropped", {
  body <- list(
    `_embedded` = list(
      associations = list(
        list(p_value = 1e-8),
        list(association_id = 7, p_value = 1e-9)
      )
    )
  )
  expect_identical(gwas_parse_associations(body)$association_id, "7")
})

# --- Trap: p-values below the double range arrive as 0 -----------------------

test_that("neg_log10_p comes from the mantissa and exponent", {
  # rs429358 and Alzheimer disease has p = 1e-5698. The JSON number p_value
  # underflows to 0, and -log10(0) is Inf. The mantissa and exponent keep the
  # exact value.
  body <- read_fixture("gwas_rs429358.json")
  out <- gwas_parse_associations(body)
  first <- body$`_embedded`$associations[[1]]

  expect_identical(first$p_value, 0)
  expect_identical(first$pvalue_exponent, -5698L)
  expect_true(all(out$p_value == 0))
  expect_true(all(is.finite(out$neg_log10_p)))
  expect_identical(out$neg_log10_p[1], 5698)
  expect_equal(out$neg_log10_p[2], 5557 - log10(3))
})

test_that("an ordinary p-value gives the same neg_log10_p either way", {
  out <- gwas_parse_associations(read_fixture("gwas_rs7903146.json"))
  expect_equal(out$neg_log10_p, -log10(out$p_value))
})

test_that("p_value is rebuilt when only the mantissa and exponent are sent", {
  body <- list(
    `_embedded` = list(
      associations = list(
        list(association_id = 1, pvalue_mantissa = 3, pvalue_exponent = -9),
        list(association_id = 2, p_value = 4e-8)
      )
    )
  )
  out <- gwas_parse_associations(body)

  expect_equal(out$p_value, c(3e-9, 4e-8))
  expect_equal(out$neg_log10_p, -log10(c(3e-9, 4e-8)))
})

test_that("a mantissa of 0 gives NA, not Inf", {
  body <- list(
    `_embedded` = list(
      associations = list(
        list(association_id = 1, pvalue_mantissa = 0, pvalue_exponent = -8),
        list(
          association_id = 2,
          pvalue_mantissa = 0,
          pvalue_exponent = -8,
          p_value = 3e-8
        )
      )
    )
  )
  expect_no_warning(out <- gwas_parse_associations(body))

  expect_true(is.na(out$neg_log10_p[1]))
  expect_true(is.na(out$p_value[1]))
  expect_equal(out$neg_log10_p[2], -log10(3e-8))
})

test_that("NR in a numeric field is NA, with no warning", {
  body <- list(
    `_embedded` = list(
      associations = list(
        list(
          association_id = 1,
          p_value = "NR",
          pvalue_mantissa = "NR",
          pvalue_exponent = "NR",
          or_per_copy_num = "NR",
          beta_num = "-",
          ci_lower = "NR",
          ci_upper = "[NR]"
        )
      )
    )
  )
  expect_no_warning(out <- gwas_parse_associations(body))

  expect_true(is.na(out$p_value))
  expect_true(is.na(out$neg_log10_p))
  expect_true(is.na(out$odds_ratio))
  expect_true(is.na(out$beta))
  expect_true(is.na(out$ci_lower))
  expect_true(is.na(out$ci_upper))
})

# --- Trap: the effect is an odds ratio or a beta, in different fields --------

test_that("an odds-ratio row fills odds_ratio and leaves beta empty", {
  # An odds-ratio row carries or_per_copy_num and or_value, and its beta text
  # is "-".
  body <- read_fixture("gwas_rs7903146.json")
  out <- gwas_parse_associations(body)

  expect_identical(body$`_embedded`$associations[[3]]$beta, "-")
  expect_identical(out$odds_ratio[3], 1.4)
  expect_true(is.na(out$beta[3]))
  expect_true(is.na(out$beta_unit[3]))
  expect_true(is.na(out$beta_direction[3]))
})

test_that("a beta row has its beta text split into number, unit, direction", {
  # A beta row has no odds-ratio keys, and beta_num, beta_unit and
  # beta_direction from the spec never arrive. The effect is one string.
  body <- read_fixture("gwas_rs7903146.json")
  first <- body$`_embedded`$associations[[1]]
  out <- gwas_parse_associations(body)

  expect_identical(first$beta, "0.05 % HbA1C decrease")
  expect_null(first$or_value)
  expect_null(first$beta_num)
  # beta carries no sign: a decrease is a positive number, and the direction
  # is in beta_direction.
  expect_identical(out$beta[1], 0.05)
  expect_identical(out$beta_unit[1], "% HbA1C")
  expect_identical(out$beta_direction[1], "decrease")
  expect_true(is.na(out$odds_ratio[1]))
})

test_that("the beta text is split whatever the unit", {
  body <- list(
    `_embedded` = list(
      associations = list(
        list(association_id = 1, beta = "0.1437 unit increase"),
        list(association_id = 2, beta = "0.205543 mmol/L increase"),
        list(association_id = 3, beta = "1.2e-3 unit"),
        list(association_id = 4, beta = "-"),
        list(association_id = 5, beta = "")
      )
    )
  )
  out <- gwas_parse_associations(body)

  expect_equal(out$beta, c(0.1437, 0.205543, 1.2e-3, NA, NA))
  expect_identical(out$beta_unit, c("unit", "mmol/L", "unit", NA, NA))
  expect_identical(
    out$beta_direction,
    c("increase", "increase", NA, NA, NA)
  )
})

test_that("the spec's split beta fields win when they are present", {
  body <- list(
    `_embedded` = list(
      associations = list(
        list(
          association_id = 1,
          beta = "9 other decrease",
          beta_num = 0.3,
          beta_unit = "cm",
          beta_direction = "increase"
        )
      )
    )
  )
  out <- gwas_parse_associations(body)

  expect_identical(out$beta, 0.3)
  expect_identical(out$beta_unit, "cm")
  expect_identical(out$beta_direction, "increase")
})

test_that("a row with no effect at all has NA in both effect columns", {
  # Association 164634754, rs7903146 in GCST90492734, as the live API sent it:
  # beta "-", range "-" and no odds-ratio keys.
  body <- list(
    `_embedded` = list(
      associations = list(
        list(
          association_id = 164634754,
          beta = "-",
          range = "-",
          pvalue_mantissa = 3,
          pvalue_exponent = -1315,
          p_value = 0,
          accession_id = "GCST90492734"
        )
      )
    )
  )
  out <- gwas_parse_associations(body)

  expect_true(is.na(out$odds_ratio))
  expect_true(is.na(out$beta))
  expect_true(is.na(out$ci_text))
  expect_equal(out$neg_log10_p, 1315 - log10(3))
})

test_that("or_value is read when or_per_copy_num is missing", {
  body <- list(
    `_embedded` = list(
      associations = list(
        list(association_id = 1, or_value = "1.33"),
        list(association_id = 2, or_value = "NR")
      )
    )
  )
  expect_equal(gwas_parse_associations(body)$odds_ratio, c(1.33, NA))
})

# --- Trap: "?", "NR" and "-" mean not known ----------------------------------

test_that("a risk allele of ? is NA", {
  # The file-header docs write the risk allele as "?" when it is unknown.
  body <- read_fixture("gwas_rs7903146.json")
  out <- gwas_parse_associations(body)

  expect_identical(
    body$`_embedded`$associations[[8]]$snp_allele[[1]]$effect_allele,
    "?"
  )
  expect_true(is.na(out$risk_allele[8]))
  expect_identical(out$rsid[8], "rs7903146")
})

test_that("NR in a frequency or an interval is NA, not text or an error", {
  body <- read_fixture("gwas_rs7903146.json")
  records <- body$`_embedded`$associations
  out <- gwas_parse_associations(body)

  expect_identical(records[[3]]$risk_frequency, "NR")
  expect_true(is.na(out$risk_allele_frequency[3]))
  expect_identical(out$risk_allele_frequency[1], 0.72)
  expect_identical(records[[12]]$range, "[NR]")
  expect_true(is.na(out$ci_text[12]))
})

test_that("an empty p-value description is NA", {
  body <- read_fixture("gwas_rs7903146.json")
  expect_identical(body$`_embedded`$associations[[1]]$pvalue_description, "")
  expect_true(all(is.na(gwas_parse_associations(body)$p_value_context)))

  subgroup <- list(
    `_embedded` = list(
      associations = list(
        list(association_id = 1, pvalue_description = "(females)")
      )
    )
  )
  expect_identical(
    gwas_parse_associations(subgroup)$p_value_context,
    "(females)"
  )
})

test_that("a haplotype keeps every SNP and a ? among known alleles", {
  body <- list(
    `_embedded` = list(
      associations = list(
        list(
          association_id = 1,
          snp_allele = list(
            list(rs_id = "rs1", effect_allele = "A"),
            list(rs_id = "rs2", effect_allele = "?")
          )
        ),
        list(
          association_id = 2,
          snp_allele = list(
            list(rs_id = "rs3", effect_allele = "?"),
            list(rs_id = "rs4", effect_allele = "?")
          )
        )
      )
    )
  )
  out <- gwas_parse_associations(body)

  expect_identical(out$rsid, c("rs1; rs2", "rs3; rs4"))
  expect_identical(out$risk_allele, c("A; ?", NA))
})

test_that("a value left out of a pair keeps its place in both columns", {
  # rsid and risk_allele come from the same snp_allele array, and efo_id and
  # efo_trait from the same efo_traits array, so the nth value of one column
  # belongs with the nth value of the other.
  body <- list(
    `_embedded` = list(
      associations = list(
        list(
          association_id = 1,
          snp_allele = list(
            list(rs_id = "rs1", effect_allele = "?"),
            list(effect_allele = "G"),
            list(rs_id = "rs3", effect_allele = "T")
          ),
          efo_traits = list(
            list(efo_id = "EFO_1", efo_trait = "a"),
            list(efo_trait = "b"),
            list(efo_id = "EFO_3", efo_trait = "")
          )
        )
      )
    )
  )
  out <- gwas_parse_associations(body)

  expect_identical(out$rsid, "rs1; NA; rs3")
  expect_identical(out$risk_allele, "?; G; T")
  expect_identical(out$efo_id, "EFO_1; NA; EFO_3")
  expect_identical(out$efo_trait, "a; b; NA")
})

test_that("a multi-SNP row lists locations and genes in the Catalog's order, not the order of rsid", {
  # rs10484554 is at 6:31306778 and rs4349859 at 6:31398010. The Catalog
  # lists the SNPs one way round and the locations the other, and sends three
  # genes for the two SNPs, so neither column pairs with rsid by position.
  body <- read_fixture("gwas_rs10484554.json")
  out <- gwas_parse_associations(body)

  expect_identical(out$association_id, "35614257")
  expect_identical(out$rsid, "rs4349859; rs10484554")
  expect_identical(out$location, "6:31306778; 6:31398010")
  expect_identical(out$mapped_genes, "HLA-B; LINC02571; MICA-AS1")
})

# --- Trap: the confidence interval is not always split -----------------------

test_that("an interval the Catalog did not split keeps its text", {
  # "[1.28, 2.02]" arrives with no ci_lower or ci_upper.
  body <- read_fixture("gwas_rs7903146.json")
  record <- body$`_embedded`$associations[[13]]
  out <- gwas_parse_associations(body)

  expect_null(record$ci_lower)
  expect_true(is.na(out$ci_lower[13]))
  expect_true(is.na(out$ci_upper[13]))
  expect_identical(out$ci_text[13], "[1.28, 2.02]")
  expect_identical(out$ci_lower[3], 1.34)
  expect_identical(out$ci_upper[3], 1.46)
})

# --- Trap: trait ids are not all EFO -----------------------------------------

test_that("MONDO, HP and OBA ids pass through as given", {
  out <- gwas_parse_associations(read_fixture("gwas_nf1.json"))
  expect_identical(out$efo_id[1], "OBA_2050533")

  rs7903146 <- gwas_parse_associations(read_fixture("gwas_rs7903146.json"))
  expect_identical(rs7903146$efo_id[3], "MONDO_0005148")
})

test_that("several traits are joined in the same order in id and name", {
  out <- gwas_parse_associations(read_fixture("gwas_rs429358.json"))

  expect_identical(out$efo_id[1], "MONDO_0004975; EFO_0009268")
  expect_identical(
    out$efo_trait[1],
    "Alzheimer disease; family history of Alzheimer\u2019s disease"
  )
})

# --- Each row's link points at its own study ---------------------------------

test_that("source_url names the study on its own row", {
  body <- read_fixture("gwas_rs7903146.json")
  out <- gwas_parse_associations(body)

  expect_identical(basename(out$source_url), out$study_accession)
  expect_match(out$source_url[1], "^https://www.ebi.ac.uk/gwas/studies/GCST")

  no_study <- list(
    `_embedded` = list(
      associations = list(
        list(association_id = 1),
        list(association_id = 2, accession_id = "GCST000712")
      )
    )
  )
  expect_identical(
    gwas_parse_associations(no_study)$source_url,
    c(NA, "https://www.ebi.ac.uk/gwas/studies/GCST000712")
  )
})

# --- The request -------------------------------------------------------------

# A mock that records every request and answers with `body`.
gwas_capture <- function(seen, body = '{"page":{"totalElements":0}}') {
  function(req) {
    seen$reqs <- c(seen$reqs, list(req))
    mock_json(body)
  }
}

test_that("an rsID goes to v2 as rs_id, lower case, sorted by p-value", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_capture(seen))

  gwas_associations(rsid = " RS7903146 ")

  url <- seen$reqs[[1]]$url
  expect_match(url, "/gwas/rest/api/v2/associations?", fixed = TRUE)
  expect_match(url, "rs_id=rs7903146", fixed = TRUE)
  # Without a sort the newest associations come first, so a capped read would
  # keep those instead of the strongest.
  expect_match(url, "sort=p_value", fixed = TRUE)
  expect_match(url, "direction=asc", fixed = TRUE)
  expect_match(url, "size=25", fixed = TRUE)
  # Pages are zero-based.
  expect_match(url, "page=0", fixed = TRUE)
  expect_false(grepl("mapped_gene", url, fixed = TRUE))
})

test_that("a gene symbol goes in whole as mapped_gene", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_capture(seen))

  gwas_associations(symbol = "HLA-DRB1")

  url <- seen$reqs[[1]]$url
  expect_match(url, "mapped_gene=HLA-DRB1&", fixed = TRUE)
  expect_false(grepl("rs_id", url, fixed = TRUE))
})

test_that("a symbol that looks like an rsID stays a gene", {
  # The Catalog maps variants to the gene RS1, so the argument decides.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_capture(seen))

  gwas_associations(symbol = "RS1")

  expect_match(seen$reqs[[1]]$url, "mapped_gene=RS1&", fixed = TRUE)
})

test_that("a bare number or a malformed rsID never reaches the network", {
  # The Catalog answers rs_id=7412 with HTTP 200 and an empty page.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_capture(seen))

  bare <- gwas_associations(rsid = "7412")
  expect_identical(bare$status, "no_data")
  expect_match(bare$detail, "rsID")
  expect_identical(gwas_associations(rsid = "rs74x12")$status, "no_data")
  expect_identical(
    gwas_associations(rsid = "rs7412&size=500")$status,
    "no_data"
  )
  expect_null(seen$reqs)
})

test_that("no usable rsID or symbol never reaches the network", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_capture(seen))

  expect_identical(gwas_associations()$status, "no_data")
  expect_identical(gwas_associations(rsid = "")$status, "no_data")
  expect_identical(gwas_associations(symbol = NA)$status, "no_data")
  expect_identical(gwas_associations(symbol = "!!")$status, "no_data")
  expect_null(seen$reqs)
})

test_that("caller errors stop before any request", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_capture(seen))

  expect_error(
    gwas_associations(rsid = "rs7412", symbol = "APOE"),
    "not both"
  )
  expect_error(gwas_associations(rsid = c("rs7412", "rs429358")), "rsid")
  expect_error(gwas_associations(symbol = c("APOE", "NF1")), "symbol")
  expect_error(gwas_associations("rs7412", page_size = 0), "page_size")
  expect_error(gwas_associations("rs7412", page_size = 2.5), "page_size")
  expect_error(gwas_associations("rs7412", max_pages = 0), "max_pages")
  expect_error(gwas_associations("rs7412", max_pages = Inf), "max_pages")
  expect_error(gwas_associations("rs7412", max_pages = 2.5), "max_pages")
  expect_null(seen$reqs)
})

test_that("a page size over the API's 500 is refused before any request", {
  # The Catalog answers size=501 with HTTP 400.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_capture(seen))

  expect_error(gwas_associations("rs7412", page_size = 501), "500")
  expect_null(seen$reqs)
})

test_that("the default timeout is 60 seconds, not biohttp's 15", {
  # A 20-record page can take more than 30 seconds.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_capture(seen))

  gwas_associations(rsid = "rs7412")
  expect_identical(seen$reqs[[1]]$options$timeout_ms, 60000)

  gwas_associations(rsid = "rs429358", timeout = 5)
  expect_identical(seen$reqs[[2]]$options$timeout_ms, 5000)
})

# --- The rate limit ----------------------------------------------------------

test_that("the default throttle stays under 15 a second and 100 a minute", {
  # One token bucket: at most capacity + rate * t requests in any t seconds.
  rate <- GWAS_THROTTLE$capacity / GWAS_THROTTLE$fill_time_s

  expect_lte(GWAS_THROTTLE$capacity + rate * 1, 15)
  expect_lte(GWAS_THROTTLE$capacity + rate * 60, 100)
})

test_that("requests use the GWAS bucket, not the shared EBI host", {
  # QuickGO and InterPro are also on www.ebi.ac.uk.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_capture(seen))

  gwas_associations(rsid = "rs7412")
  gwas_associations(rsid = "rs429358", throttle = NULL)

  expect_identical(
    seen$reqs[[1]]$policies$throttle_realm,
    "www.ebi.ac.uk/gwas"
  )
  expect_null(seen$reqs[[2]]$policies$throttle_realm)
})

# --- The answers -------------------------------------------------------------

test_that("the recorded page comes back as an ok table", {
  reset_transport()
  body <- paste(
    readLines(test_path("fixtures", "gwas_nf1.json"), warn = FALSE),
    collapse = "\n"
  )
  # The fixture's page says 37 pages of 5. One is read.
  httr2::local_mocked_responses(function(req) mock_json(body))

  res <- gwas_associations(
    symbol = "NF1",
    page_size = 5,
    max_pages = 1,
    throttle = NULL
  )

  expect_true(res$ok)
  expect_identical(res$source, "GWAS Catalog")
  expect_identical(nrow(biohttp::body_or_null(res)), 5L)
  expect_match(res$detail, "read 5 of 184 associations")
})

test_that("an empty answer is no_data", {
  reset_transport()
  body <- paste(
    readLines(test_path("fixtures", "gwas_empty.json"), warn = FALSE),
    collapse = "\n"
  )
  httr2::local_mocked_responses(function(req) mock_json(body))

  res <- gwas_associations(rsid = "rs999999999999", throttle = NULL)

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "no associations for rs999999999999")
})

test_that("a failed request returns the failing envelope", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"status":500,"error":"Internal Server Error"}', status = 500L)
  })

  res <- gwas_associations(rsid = "rs7412", throttle = NULL, max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$http, 500L)
  expect_identical(res$source, "GWAS Catalog")
})

# --- Paging ------------------------------------------------------------------

# A mock GWAS Catalog that serves `pages` pages of two associations each, with
# zero-based page numbers, and records the pages asked for. The p-values grow
# with the page, as they do under sort=p_value.
#
# - fail_page answers with HTTP fail_status.
# - empty_page answers 200 with no `_embedded`, as the Catalog does for an
#   empty page.
# - release_page gives one more association in totalElements than the other
#   pages, as a page read after a new Catalog release would.
# - repeat_page starts with the last association of the page before it.
# - links_only leaves out the `page` block and links each page to the next.
# - links_total, with links_only, sends a `page` block that holds that
#   totalElements and no totalPages.
# - release_unsorted gives one more association in totalElements on every
#   answer to a request with no sort.
#
# seen$sorted says, for each page asked for, whether the request had a sort.
gwas_page_mock <- function(
  pages,
  seen,
  fail_page = NULL,
  fail_status = 503L,
  empty_page = NULL,
  release_page = NULL,
  repeat_page = NULL,
  links_only = FALSE,
  links_total = NULL,
  release_unsorted = FALSE,
  total = 2L * pages
) {
  function(req) {
    query <- httr2::url_parse(req$url)$query
    page <- as.integer(query$page)
    sorted <- !is.null(query$sort)
    seen$pages <- c(seen$pages, page)
    seen$sorted <- c(seen$sorted, sorted)
    if (identical(page, fail_page)) {
      return(mock_json(
        sprintf('{"status":%d}', fail_status),
        status = fail_status
      ))
    }
    ids <- page * 10L + 1:2
    if (identical(page, repeat_page)) {
      ids[1] <- (page - 1L) * 10L + 2L
    }
    records <- lapply(ids, function(id) {
      list(
        association_id = id,
        pvalue_mantissa = 1,
        pvalue_exponent = -50L + page,
        accession_id = sprintf("GCST%d", id)
      )
    })
    body <- list()
    if (!identical(page, empty_page)) {
      body$`_embedded` <- list(associations = records)
    }
    if (links_only) {
      if (!is.null(links_total)) {
        body$page <- list(size = 2L, totalElements = links_total, number = page)
      }
      if (page < pages - 1L) {
        body$`_links` <- list(
          `next` = list(
            href = sprintf("https://x/associations?page=%d", page + 1L)
          )
        )
      }
    } else {
      body$page <- list(
        size = 2L,
        totalElements = total +
          identical(page, release_page) +
          (release_unsorted && !sorted),
        totalPages = pages,
        number = page
      )
    }
    mock_json(jsonlite::toJSON(body, auto_unbox = TRUE))
  }
}

test_that("every page is read, from page 0, in order", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen))

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_true(res$ok)
  # The first request is sorted and gives the page count. Every association
  # fits in max_pages, so the pages are then read with no sort.
  expect_identical(seen$pages[seen$sorted], 0L)
  expect_identical(sort(seen$pages[!seen$sorted]), 0:2)
  expect_identical(
    biohttp::body_or_null(res)$association_id,
    c("1", "2", "11", "12", "21", "22")
  )
  expect_null(res$detail)
})

test_that("max_pages stops the paging and the envelope says so", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(5L, seen))

  res <- gwas_associations(
    rsid = "rs7412",
    page_size = 2,
    max_pages = 2,
    throttle = NULL
  )

  expect_true(res$ok)
  expect_identical(sort(seen$pages), 0:1)
  # A capped read keeps the Catalog's sort, so its pages hold the strongest.
  expect_true(all(seen$sorted))
  expect_identical(nrow(biohttp::body_or_null(res)), 4L)
  expect_match(res$detail, "read 4 of 10 associations")
  expect_match(res$detail, "strongest by p-value")
  expect_match(res$detail, "max_pages = 2")
})

test_that("a failed later page returns its envelope, not a short table", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen, fail_page = 2L))

  res <- gwas_associations(
    rsid = "rs7412",
    page_size = 2,
    throttle = NULL,
    max_tries = 1
  )

  expect_false(res$ok)
  expect_identical(res$http, 503L)
  expect_match(res$detail, "page=2", fixed = TRUE)
})

test_that("a 404 on a later page is an error, not no_data", {
  # biohttp calls a 404 no_data, but page 0 had associations.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(3L, seen, fail_page = 2L, fail_status = 404L)
  )

  res <- gwas_associations(
    rsid = "rs7412",
    page_size = 2,
    throttle = NULL,
    max_tries = 1
  )

  expect_identical(res$status, "error")
  expect_identical(res$http, 404L)
  expect_null(res$data)
  expect_match(res$detail, "page=2", fixed = TRUE)
})

test_that("a timeout on a later page stays a timeout", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(3L, seen, fail_page = 1L, fail_status = 408L)
  )

  res <- gwas_associations(
    rsid = "rs7412",
    page_size = 2,
    throttle = NULL,
    max_tries = 1
  )

  expect_identical(res$status, "timeout")
  expect_null(res$data)
})

test_that("an empty later page is an error, not a short table", {
  # The Catalog answers a page past the last one with 200 and no _embedded.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen, empty_page = 1L))

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "page=1", fixed = TRUE)
})

test_that("a last page with fewer associations than the total is an error", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen, empty_page = 2L))

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "page=2", fixed = TRUE)
})

test_that("pages from two Catalog releases are an error", {
  # A page whose totalElements differs from page 0's was read from another
  # release, so its rows do not line up with the rest.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen, release_page = 2L))

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "release", fixed = TRUE)
})

test_that("a full read that is short after a repeat is dropped is an error", {
  # Page 1 repeats association 2, so association 11 was never read.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen, repeat_page = 1L))

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "twice", fixed = TRUE)
  expect_match(res$detail, "5 read are fewer than the 6", fixed = TRUE)
  # The Catalog sends the same pages again, so a cache reset changes nothing.
  expect_false(grepl("cache_reset", res$detail, fixed = TRUE))
})

test_that("a repeat in a capped read is dropped and the result stays ok", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen, repeat_page = 1L))

  res <- gwas_associations(
    rsid = "rs7412",
    page_size = 2,
    max_pages = 2,
    throttle = NULL
  )

  expect_true(res$ok)
  expect_identical(
    biohttp::body_or_null(res)$association_id,
    c("1", "2", "12")
  )
  expect_match(res$detail, "read 3 of 6 associations", fixed = TRUE)
  expect_match(res$detail, "1 association(s) came back twice", fixed = TRUE)
  expect_match(res$detail, "may be missing", fixed = TRUE)
})

# A mock GWAS Catalog with five associations, in pages of two. Associations
# 40 and 30 have the same p-value. Sorted by p-value, page 1 repeats
# association 40 from page 0 and association 30 is on no page. With no sort
# the associations come by id, newest first, each one once. The live Catalog
# does both: sorted by p-value in pages of 25, rs7412 has associations
# 228233882, 228177720 and 228085882, all at p = 1e-323, on pages 6 and 7,
# with 9 of its 1185 associations on no page, and the same pages come back
# when asked again.
gwas_tie_mock <- function(seen) {
  exponent <- c(`50` = -9L, `40` = -30L, `30` = -30L, `20` = -50L, `10` = -5L)
  sorted_pages <- list(c(20L, 40L), c(40L, 50L), 10L)
  plain_pages <- list(c(50L, 40L), c(30L, 20L), 10L)
  function(req) {
    query <- httr2::url_parse(req$url)$query
    page <- as.integer(query$page)
    sorted <- !is.null(query$sort)
    seen$pages <- c(seen$pages, page)
    seen$sorted <- c(seen$sorted, sorted)
    ids <- if (sorted) sorted_pages[[page + 1L]] else plain_pages[[page + 1L]]
    body <- list(
      `_embedded` = list(
        associations = lapply(ids, function(id) {
          list(
            association_id = id,
            pvalue_mantissa = 1,
            pvalue_exponent = exponent[[as.character(id)]]
          )
        })
      ),
      page = list(size = 2L, totalElements = 5L, totalPages = 3L, number = page)
    )
    mock_json(jsonlite::toJSON(body, auto_unbox = TRUE))
  }
}

test_that("a full read holds every association when p-values tie at a page edge", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_tie_mock(seen))

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_null(res$detail)
  # Strongest first, and the tied pair in the order the Catalog listed it.
  expect_identical(out$association_id, c("20", "40", "30", "50", "10"))
  expect_identical(out$neg_log10_p, c(50, 30, 30, 9, 5))
  expect_identical(sort(seen$pages[!seen$sorted]), 0:2)
})

test_that("a capped read with a tie at a page edge is ok and says what may be missing", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_tie_mock(seen))

  res <- gwas_associations(
    rsid = "rs7412",
    page_size = 2,
    max_pages = 2,
    throttle = NULL
  )

  expect_true(res$ok)
  expect_true(all(seen$sorted))
  expect_identical(
    biohttp::body_or_null(res)$association_id,
    c("20", "40", "50")
  )
  expect_match(res$detail, "read 3 of 5 associations", fixed = TRUE)
  expect_match(res$detail, "tied", fixed = TRUE)
  expect_false(grepl("cache_reset", res$detail, fixed = TRUE))
})

test_that("an association with no p-value sorts last in a full read", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    query <- httr2::url_parse(req$url)$query
    page <- as.integer(query$page)
    records <- list(
      list(list(association_id = 4), list(association_id = 3, p_value = 1e-6)),
      list(list(association_id = 2, p_value = 1e-9))
    )[[page + 1L]]
    mock_json(jsonlite::toJSON(
      list(
        `_embedded` = list(associations = records),
        page = list(totalElements = 3L, totalPages = 2L)
      ),
      auto_unbox = TRUE
    ))
  })

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_identical(biohttp::body_or_null(res)$association_id, c("2", "3", "4"))
})

test_that("a full read whose pages count more than the first request is an error", {
  # The first, sorted request and the pages read after it come from two
  # Catalog releases.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(3L, seen, release_unsorted = TRUE)
  )

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_match(res$detail, "release", fixed = TRUE)
})

test_that("an association the Catalog lists twice is kept once in a full read", {
  # The Catalog counts 5, and the 5 distinct ids are all here.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(3L, seen, repeat_page = 1L, total = 5L)
  )

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)
  ids <- biohttp::body_or_null(res)$association_id

  expect_true(res$ok)
  expect_identical(ids, c("1", "2", "12", "21", "22"))
  expect_match(res$detail, "twice", fixed = TRUE)
})

test_that("without a page count, each page's next link is followed", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen, links_only = TRUE))

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_true(res$ok)
  expect_identical(seen$pages, 0:2)
  expect_identical(nrow(biohttp::body_or_null(res)), 6L)
  expect_null(res$detail)
})

test_that("without a page count, max_pages still stops the paging", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen, links_only = TRUE))

  res <- gwas_associations(
    rsid = "rs7412",
    page_size = 2,
    max_pages = 2,
    throttle = NULL
  )

  expect_true(res$ok)
  expect_identical(seen$pages, 0:1)
  expect_identical(nrow(biohttp::body_or_null(res)), 4L)
  expect_match(res$detail, "read 4 associations", fixed = TRUE)
  expect_match(res$detail, "max_pages = 2", fixed = TRUE)
})

test_that("without a page count or a total, a repeat is dropped and the result stays ok", {
  # Such a read is sorted by p-value, page after page, so a repeat is a tie
  # at a page edge, and there is no count to check the table against.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(3L, seen, links_only = TRUE, repeat_page = 1L)
  )

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_true(res$ok)
  expect_identical(seen$pages, 0:2)
  expect_true(all(seen$sorted))
  expect_identical(
    biohttp::body_or_null(res)$association_id,
    c("1", "2", "12", "21", "22")
  )
  expect_match(res$detail, "1 association(s) came back twice", fixed = TRUE)
  expect_match(res$detail, "sent no count", fixed = TRUE)
  expect_match(res$detail, "tied at a page edge may be missing", fixed = TRUE)
  expect_false(grepl("max_pages", res$detail, fixed = TRUE))
})

test_that("without a page count but with a total, a read that is short after a repeat is an error", {
  # The page block holds totalElements and no totalPages. The Catalog counts
  # 6 and the table holds 5, so an association was not read.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(
      3L,
      seen,
      links_only = TRUE,
      links_total = 6L,
      repeat_page = 1L
    )
  )

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_identical(res$status, "error")
  expect_null(res$data)
  expect_identical(seen$pages, 0:2)
  expect_match(res$detail, "5 read are fewer than the 6", fixed = TRUE)
  expect_false(grepl("sent no count", res$detail, fixed = TRUE))
})

test_that("without a page count but with a total, a repeat is kept once when the table holds the total", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(
      3L,
      seen,
      links_only = TRUE,
      links_total = 5L,
      repeat_page = 1L
    )
  )

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_true(res$ok)
  expect_identical(
    biohttp::body_or_null(res)$association_id,
    c("1", "2", "12", "21", "22")
  )
  expect_match(res$detail, "twice", fixed = TRUE)
  expect_false(grepl("sent no count", res$detail, fixed = TRUE))
  expect_false(grepl("may be missing", res$detail, fixed = TRUE))
})

test_that("without a page count, a repeat in a read that max_pages stopped is dropped too", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(3L, seen, links_only = TRUE, repeat_page = 1L)
  )

  res <- gwas_associations(
    rsid = "rs7412",
    page_size = 2,
    max_pages = 2,
    throttle = NULL
  )

  expect_true(res$ok)
  expect_identical(
    biohttp::body_or_null(res)$association_id,
    c("1", "2", "12")
  )
  expect_match(res$detail, "read 3 associations", fixed = TRUE)
  expect_match(res$detail, "1 association(s) came back twice", fixed = TRUE)
  expect_match(res$detail, "may be missing", fixed = TRUE)
})

test_that("without a page count, an empty page that links on is an error", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(3L, seen, links_only = TRUE, empty_page = 1L)
  )

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_identical(res$status, "error")
  expect_match(res$detail, "page=1", fixed = TRUE)
})

test_that("without a page count, an empty last page is an error", {
  # Page 1 linked to page 2, which answers {} as the Catalog does past the
  # end, so the rows page 1 promised are missing.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    gwas_page_mock(3L, seen, links_only = TRUE, empty_page = 2L)
  )

  res <- gwas_associations(rsid = "rs7412", page_size = 2, throttle = NULL)

  expect_identical(res$status, "error")
  expect_match(res$detail, "page=2", fixed = TRUE)
})

test_that("max_active goes to get_json_many() and not to get_json()", {
  # get_json() has no max_active argument, so passing it through `...` to
  # both would fail with "unused argument".
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(gwas_page_mock(3L, seen))

  res <- gwas_associations(
    rsid = "rs7412",
    page_size = 2,
    max_active = 1,
    throttle = NULL
  )

  expect_true(res$ok)
  expect_identical(sort(seen$pages[!seen$sorted]), 0:2)
})
