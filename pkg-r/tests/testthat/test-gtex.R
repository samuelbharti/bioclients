# --- The recorded fixtures --------------------------------------------------

test_that("the recorded GTEx reference fixture parses to the versioned id", {
  body <- read_fixture("gtex_reference_tp53.json")
  out <- gtex_parse_reference(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$symbol[1], "TP53")
  expect_identical(out$gencode_id[1], "ENSG00000141510.16")
  expect_identical(out$entrez[1], "7157")
})

test_that("the recorded GTEx expression fixture parses to tissue medians", {
  body <- read_fixture("gtex_tp53.json")
  out <- gtex_parse_expression(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$tissue_id[1], "Adipose_Subcutaneous")
  expect_identical(out$tissue[1], "Adipose Subcutaneous")
  expect_equal(out$median_tpm[1], 22.459)
  expect_identical(out$gencode_id[1], "ENSG00000141510.16")
})

test_that("the second recorded expression fixture parses too", {
  body <- read_fixture("gtex_median_tp53.json")
  out <- gtex_parse_expression(body)

  expect_identical(out$tissue[1], "Nerve Tibial")
  expect_equal(out$median_tpm[1], 30.5)
})

test_that("a row with no median is dropped, not carried as NA", {
  body <- list(
    data = list(
      list(median = 5, tissueSiteDetailId = "Liver"),
      list(tissueSiteDetailId = "Brain_Cortex")
    )
  )
  out <- gtex_parse_expression(body)

  expect_identical(nrow(out), 1L)
  expect_identical(out$tissue, "Liver")
})

test_that("an empty response parses to NULL", {
  expect_null(gtex_parse_reference(list(data = list())))
  expect_null(gtex_parse_expression(list(data = list())))
})

# --- The versioned-id requirement --------------------------------------------
# GTEx needs a versioned GENCODE id and a datasetId. An unversioned Ensembl id,
# which is what MyGene and most other sources hand you, returns nothing. There
# is no way to derive the version, so it has to be looked up.

test_that("an expression lookup resolves the versioned id first", {
  reset_transport()
  urls <- character()
  reference <- paste(
    readLines(
      testthat::test_path("fixtures", "gtex_reference_tp53.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  expression <- paste(
    readLines(testthat::test_path("fixtures", "gtex_tp53.json"), warn = FALSE),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("reference/gene", req$url, fixed = TRUE)) {
      return(mock_json(reference))
    }
    mock_json(expression)
  })

  res <- gtex_median_expression("TP53")

  expect_true(res$ok)
  expect_length(urls, 2)
  expect_match(urls[1], "reference/gene")
  # The versioned id from the first call is what the second one asks with.
  expect_match(urls[2], "ENSG00000141510\\.16")
  expect_match(urls[2], "datasetId=gtex_v8")
})

test_that("a known versioned id skips the reference lookup", {
  reset_transport()
  urls <- character()
  expression <- paste(
    readLines(testthat::test_path("fixtures", "gtex_tp53.json"), warn = FALSE),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json(expression)
  })

  res <- gtex_median_expression(gencode_id = "ENSG00000141510.16")

  expect_true(res$ok)
  expect_length(urls, 1)
  expect_false(grepl("reference/gene", urls[1], fixed = TRUE))
})

test_that("a gene GTEx does not know stops before the expression call", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"data":[]}')
  })

  res <- gtex_median_expression("NOSUCHGENE")

  expect_identical(res$status, "no_data")
  # Only the lookup is sent, because asking for expression with no id cannot
  # succeed.
  expect_identical(calls, 1L)
})

test_that("a blank gene is no_data and never reaches the network", {
  reset_transport()
  expect_identical(gtex_gene_reference("")$status, "no_data")
  expect_identical(gtex_median_expression("")$status, "no_data")
})

# --- Several gene ids for one symbol -----------------------------------------
# GENCODE v26 lists two genes under some symbols. The first one listed can be
# a non-coding gene that overlaps the real one, or an id with no expression
# data at all.

# A mocked GTEx: the reference lookup answers `reference`, and each expression
# request answers the fixture named for its gencodeId in `expression`. An id
# with no entry there answers an empty page. `seen` collects the urls.
mock_gtex <- function(reference, expression, seen) {
  read <- function(name) {
    paste(
      readLines(testthat::test_path("fixtures", name), warn = FALSE),
      collapse = ""
    )
  }
  function(req) {
    seen$urls <- c(seen$urls, req$url)
    if (grepl("reference/gene", req$url, fixed = TRUE)) {
      return(mock_json(read(reference)))
    }
    asked <- sub(".*gencodeId=([^&]+).*", "\\1", req$url)
    if (!asked %in% names(expression)) {
      return(mock_json(read("gtex_median_matr3_empty.json")))
    }
    mock_json(read(expression[[asked]]))
  }
}

test_that("the protein-coding gene is asked first and used", {
  # ELFN2: the sense-overlapping gene is listed first.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_elfn2.json",
    list(
      ENSG00000243902.6 = "gtex_median_elfn2_overlapping.json",
      ENSG00000166897.14 = "gtex_median_elfn2_coding.json"
    ),
    seen
  ))

  res <- gtex_median_expression("ELFN2")

  expect_true(res$ok)
  expect_identical(unique(res$data$gencode_id), "ENSG00000166897.14")
  expect_equal(res$data$median_tpm[1], 0.0917216)
  # One lookup and one expression request. The second id is never asked.
  expect_length(seen$urls, 2)
  expect_match(
    res$detail,
    "GTEx lists 2 gene ids for ELFN2. ENSG00000166897.14 (protein coding) is used",
    fixed = TRUE
  )
  expect_match(
    res$detail,
    "Not used: ENSG00000243902.6 (sense overlapping, not asked)",
    fixed = TRUE
  )
})

test_that("an id with no expression data is passed over", {
  # MATR3: the first id listed has no expression data in GTEx v8.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_matr3.json",
    list(ENSG00000015479.18 = "gtex_median_matr3.json"),
    seen
  ))

  res <- gtex_median_expression("MATR3")

  expect_true(res$ok)
  expect_identical(unique(res$data$gencode_id), "ENSG00000015479.18")
  expect_length(seen$urls, 3)
  expect_match(
    res$detail,
    "ENSG00000015479.18 (protein coding) is used",
    fixed = TRUE
  )
  expect_match(
    res$detail,
    "ENSG00000280987.4 (protein coding, no expression data)",
    fixed = TRUE
  )
})

test_that("an id whose medians are all zero is passed over", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_matr3.json",
    list(
      ENSG00000280987.4 = "gtex_median_elfn2_overlapping.json",
      ENSG00000015479.18 = "gtex_median_matr3.json"
    ),
    seen
  ))

  res <- gtex_median_expression("MATR3")

  expect_true(res$ok)
  expect_equal(res$data$median_tpm[1], 6.15618)
  expect_match(
    res$detail,
    "ENSG00000280987.4 (protein coding, all medians zero)",
    fixed = TRUE
  )
})

test_that("an id whose medians are all zero is used when no other id has data", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_matr3.json",
    list(ENSG00000280987.4 = "gtex_median_elfn2_overlapping.json"),
    seen
  ))

  res <- gtex_median_expression("MATR3")

  expect_true(res$ok)
  expect_true(all(res$data$median_tpm == 0))
  expect_length(seen$urls, 3)
  expect_match(
    res$detail,
    "ENSG00000280987.4 (protein coding, all medians zero) is used",
    fixed = TRUE
  )
})

test_that("the first id with expression ends the asking", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_matr3.json",
    list(
      ENSG00000280987.4 = "gtex_median_matr3.json",
      ENSG00000015479.18 = "gtex_median_matr3.json"
    ),
    seen
  ))

  res <- gtex_median_expression("MATR3")

  expect_true(res$ok)
  expect_length(seen$urls, 2)
  expect_match(seen$urls[2], "gencodeId=ENSG00000280987.4", fixed = TRUE)
  expect_match(
    res$detail,
    "ENSG00000015479.18 (protein coding, not asked)",
    fixed = TRUE
  )
})

test_that("several ids with no expression data are no_data, with the ids named", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_matr3.json",
    list(),
    seen
  ))

  res <- gtex_median_expression("MATR3")

  expect_identical(res$status, "no_data")
  expect_match(
    res$detail,
    "Gene ids asked: ENSG00000280987.4, ENSG00000015479.18",
    fixed = TRUE
  )
})

test_that("a failed request for one of several ids fails the call", {
  # A pick made from the ids that answered could be the wrong gene.
  reset_transport()
  reference <- paste(
    readLines(
      testthat::test_path("fixtures", "gtex_reference_matr3.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) {
    if (grepl("reference/gene", req$url, fixed = TRUE)) {
      return(mock_json(reference))
    }
    httr2::response(status_code = 500L)
  })

  res <- gtex_median_expression("MATR3", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$http, 500L)
})

test_that("a symbol with one gene id carries no detail", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_tp53.json",
    list(ENSG00000141510.16 = "gtex_tp53.json"),
    seen
  ))

  res <- gtex_median_expression("TP53")

  expect_true(res$ok)
  expect_null(res$detail)
  expect_length(seen$urls, 2)
})

test_that("the _PAR_Y copy of a gene id is not asked", {
  # CD99 is listed as ENSG00000002586.18 and ENSG00000002586.18_PAR_Y. They
  # are one gene, and GTEx v8 holds zero in every tissue for the second.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_cd99.json",
    list(ENSG00000002586.18 = "gtex_median_cd99.json"),
    seen
  ))

  res <- gtex_median_expression("CD99")

  expect_true(res$ok)
  expect_identical(unique(res$data$gencode_id), "ENSG00000002586.18")
  expect_length(seen$urls, 2)
  expect_false(any(grepl("PAR_Y", seen$urls, fixed = TRUE)))
  expect_null(res$detail)
})

# --- A name shared by many genes ---------------------------------------------
# Y_RNA is the name of 756 genes in GENCODE v26. The reference fixture is the
# first page of 8.

test_that("a name with many gene ids stops at the first id with expression", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_yrna.json",
    list(ENSG00000200344.1 = "gtex_median_yrna.json"),
    seen
  ))

  res <- gtex_median_expression("Y_RNA")

  expect_true(res$ok)
  expect_identical(unique(res$data$gencode_id), "ENSG00000200344.1")
  expect_length(seen$urls, 2)
  expect_match(
    res$detail,
    "GTEx lists 756 gene ids for Y_RNA, and 8 of them were read",
    fixed = TRUE
  )
  expect_match(res$detail, "Expression was asked for 1 of them", fixed = TRUE)
  expect_match(res$detail, "ENSG00000200344.1 (misc RNA) is used", fixed = TRUE)
  # Five ids are named, the one used and four others, and the rest are counted.
  expect_length(regmatches(res$detail, gregexpr("ENSG", res$detail))[[1]], 5)
  expect_match(res$detail, "and 751 more", fixed = TRUE)
})

test_that("at most five gene ids are asked for their expression", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_yrna.json",
    list(),
    seen
  ))

  res <- gtex_median_expression("Y_RNA")

  expect_identical(res$status, "no_data")
  # One lookup and five expression requests, for a reference page of 8 ids.
  expect_length(seen$urls, 6)
  expect_match(res$detail, "(5 of 756 listed)", fixed = TRUE)
})

test_that("the reference says how many gene ids GTEx lists when a page is cut", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_yrna.json",
    list(),
    seen
  ))

  res <- gtex_gene_reference("Y_RNA")

  expect_true(res$ok)
  expect_identical(nrow(res$data), 8L)
  expect_match(
    res$detail,
    "GTEx lists 756 gene ids for Y_RNA. The first 8 are returned",
    fixed = TRUE
  )
})

test_that("a reference that fits one page carries no detail", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_matr3.json",
    list(),
    seen
  ))

  res <- gtex_gene_reference("MATR3")

  expect_true(res$ok)
  expect_identical(nrow(res$data), 2L)
  expect_null(res$detail)
})

# --- Versioned ids and renamed genes -----------------------------------------

test_that("a versioned Ensembl id is looked up by its bare id", {
  # GTEx v8 holds ENSG00000141510.16. The reference lookup answers nothing for
  # another version of the id, and it answers the bare id.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(mock_gtex(
    "gtex_reference_tp53.json",
    list(ENSG00000141510.16 = "gtex_tp53.json"),
    seen
  ))

  ref <- gtex_gene_reference("ENSG00000141510.17")
  res <- gtex_median_expression("ENSG00000141510.17")

  expect_true(ref$ok)
  expect_match(seen$urls[1], "geneId=ENSG00000141510$")
  expect_true(res$ok)
  expect_identical(unique(res$data$gencode_id), "ENSG00000141510.16")
})

test_that("an unknown symbol is told which gene names GTEx v8 uses", {
  # SEPTIN9 was SEPT9 in GENCODE v26, so GTEx v8 does not know the new name.
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json('{"data":[]}'))

  res <- gtex_gene_reference("SEPTIN9")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "no reference entry for SEPTIN9", fixed = TRUE)
  expect_match(res$detail, "GENCODE v26", fixed = TRUE)
  expect_match(res$detail, "Ensembl gene id", fixed = TRUE)
})

test_that("an unknown Ensembl id gets no hint about gene names", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json('{"data":[]}'))

  res <- gtex_gene_reference("ENSG00000999999")

  expect_identical(res$status, "no_data")
  expect_false(grepl("GENCODE", res$detail, fixed = TRUE))
})
