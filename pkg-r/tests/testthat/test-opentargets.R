# --- The recorded fixtures --------------------------------------------------

test_that("the recorded target-to-disease fixture parses as expected", {
  body <- read_fixture("opentargets_tp53.json")
  out <- opentargets_parse_diseases(body, "ENSG00000141510")

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 3L)
  expect_identical(out$disease[1], "Li-Fraumeni syndrome")
  expect_identical(out$disease_id[1], "MONDO_0018875")
  expect_equal(out$score[1], 0.8763216350824885)
  expect_identical(
    out$source_url[1],
    "https://platform.opentargets.org/evidence/ENSG00000141510/MONDO_0018875"
  )
})

test_that("association rows keep Open Targets' own score order", {
  # Open Targets returns them sorted, best first, and the order is kept as
  # sent.
  body <- read_fixture("opentargets_tp53.json")
  out <- opentargets_parse_diseases(body, "ENSG00000141510")
  expect_true(all(diff(out$score) <= 0))
})

test_that("the recorded disease-search fixture parses as expected", {
  body <- read_fixture("ot_disease_search_nf1.json")
  out <- opentargets_parse_matches(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$id[1], "MONDO_0018975")
  expect_identical(out$name[1], "neurofibromatosis type 1")
  expect_equal(out$score[1], 24.871593)
  expect_match(out$description[1], "tumor predisposition")
  expect_identical(
    out$source_url[1],
    "https://platform.opentargets.org/disease/MONDO_0018975"
  )
})

# --- One parser reads both response shapes -----------------------------------

test_that("the disease parser reads the single-lookup shape too", {
  # A caller resolving a term does not know whether a search or a direct lookup
  # ran, so both shapes have to land in the same table.
  body <- list(
    data = list(
      disease = list(
        id = "EFO_0000508",
        name = "neurofibroma",
        description = "A benign nerve-sheath tumor."
      )
    )
  )
  out <- opentargets_parse_matches(body)

  expect_identical(nrow(out), 1L)
  expect_identical(out$id, "EFO_0000508")
  # A direct lookup has no relevance score to report.
  expect_true(is.na(out$score))
})

test_that("an empty search and an absent disease both parse to NULL", {
  expect_null(opentargets_parse_matches(list(
    data = list(search = list(hits = list()))
  )))
  expect_null(opentargets_parse_matches(list(data = list(disease = NULL))))
})

# --- Id handling -------------------------------------------------------------

test_that("an ontology id is not mistaken for free text", {
  expect_true(opentargets_is_id("MONDO:0018975"))
  expect_true(opentargets_is_id("EFO_0000508"))
  expect_true(opentargets_is_id("Orphanet_68336"))
  expect_true(opentargets_is_id("ORPHA:68336"))
  expect_false(opentargets_is_id("neurofibromatosis type 1"))
  expect_false(opentargets_is_id(""))
  expect_false(opentargets_is_id(NULL))
})

test_that("the colon separator is swapped and Orphanet keeps its case", {
  # Open Targets ids are underscore-separated, and Orphanet is written in
  # mixed case. Orphanet_68336 resolves and ORPHANET_68336 does not.
  expect_identical(opentargets_normalize_id("MONDO:0018975"), "MONDO_0018975")
  expect_identical(
    opentargets_normalize_id("Orphanet:68336"),
    "Orphanet_68336"
  )
  expect_identical(
    opentargets_normalize_id("Orphanet_68336"),
    "Orphanet_68336"
  )
})

test_that("an ORPHA id is rewritten to the Orphanet prefix", {
  # Orphanet writes its ids ORPHA:68336. Open Targets holds the disease as
  # Orphanet_68336 and does not know ORPHA_68336.
  expect_identical(
    opentargets_normalize_id(c(
      "ORPHA:68336",
      "ORPHA_68336",
      "orpha:68336",
      "Orpha_68336",
      " ORPHA:68336 "
    )),
    rep("Orphanet_68336", 5)
  )
  # Free text that starts with the same letters is left as it is.
  expect_identical(opentargets_normalize_id("orphan disease"), "orphan disease")
})

test_that("an ORPHA id reaches Open Targets under the Orphanet prefix", {
  reset_transport()
  seen <- list()
  httr2::local_mocked_responses(function(req) {
    seen[[length(seen) + 1]] <<- req$body$data$variables
    if (grepl("associatedTargets", req$body$data$query, fixed = TRUE)) {
      return(mock_json(paste0(
        '{"data":{"disease":{"name":"Rare genetic tumor",',
        '"associatedTargets":{"count":1,"rows":[{"score":0.5,',
        '"target":{"id":"ENSG00000141510","approvedSymbol":"TP53"}}]}}}}'
      )))
    }
    mock_json(
      '{"data":{"disease":{"id":"Orphanet_68336","name":"Rare genetic tumor"}}}'
    )
  })

  targets <- opentargets_disease_targets("ORPHA:68336")
  resolved <- opentargets_resolve_disease("orpha:68336")

  expect_identical(seen[[1]]$id, "Orphanet_68336")
  expect_identical(seen[[2]]$efoId, "Orphanet_68336")
  expect_identical(targets$status, "ok")
  expect_match(
    biohttp::body_or_null(targets)$source_url,
    "/evidence/ENSG00000141510/Orphanet_68336",
    fixed = TRUE
  )
  expect_identical(biohttp::body_or_null(resolved)$id, "Orphanet_68336")
})

test_that("a lower-case prefix is upper-cased", {
  # opentargets_is_id() ignores case, so "mondo:0018975" is looked up as an id.
  # Sent as "mondo_0018975", it would find nothing.
  expect_identical(opentargets_normalize_id("mondo:0018975"), "MONDO_0018975")
  expect_identical(opentargets_normalize_id("efo_0000508"), "EFO_0000508")
  expect_identical(opentargets_normalize_id("Hp:0001250"), "HP_0001250")
  expect_identical(
    opentargets_normalize_id("orphanet:68336"),
    "Orphanet_68336"
  )
  expect_identical(
    opentargets_normalize_id("ORPHANET_68336"),
    "Orphanet_68336"
  )
})

test_that("resolve_disease sends a lower-case id in Open Targets' form", {
  reset_transport()
  seen <- NULL
  httr2::local_mocked_responses(function(req) {
    seen <<- req$body$data
    mock_json('{"data":{"disease":{"id":"MONDO_0018975","name":"NF1"}}}')
  })

  res <- opentargets_resolve_disease("mondo:0018975")

  expect_identical(res$status, "ok")
  expect_identical(seen$variables$efoId, "MONDO_0018975")
})

# --- The disease-to-target direction -----------------------------------------

test_that("disease-to-target rows parse into a gene table", {
  body <- list(
    data = list(
      disease = list(
        name = "neurofibromatosis type 1",
        associatedTargets = list(
          count = 2,
          rows = list(
            list(
              score = 0.9,
              target = list(
                id = "ENSG00000196712",
                approvedSymbol = "NF1"
              )
            ),
            list(
              score = 0.4,
              target = list(
                id = "ENSG00000133703",
                approvedSymbol = "KRAS"
              )
            )
          )
        )
      )
    )
  )
  out <- opentargets_parse_targets(body, "MONDO_0018975")

  expect_identical(out$symbol, c("NF1", "KRAS"))
  expect_identical(out$ensembl_id[1], "ENSG00000196712")
  expect_equal(out$score, c(0.9, 0.4))
  expect_match(out$source_url[1], "ENSG00000196712/MONDO_0018975")
})

test_that("an absent target or disease parses to NULL", {
  expect_null(opentargets_parse_diseases(list(data = list(target = NULL))))
  expect_null(opentargets_parse_targets(list(data = list(disease = NULL))))
})

# --- The client half ---------------------------------------------------------

test_that("opentargets_gene_diseases returns an ok envelope with the table", {
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "opentargets_tp53.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- opentargets_gene_diseases("ENSG00000141510")

  expect_true(res$ok)
  expect_identical(res$source, "Open Targets")
  expect_identical(
    biohttp::body_or_null(res)$disease[1],
    "Li-Fraumeni syndrome"
  )
})

test_that("a GraphQL errors array inside a 200 is a failure", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"errors":[{"message":"Cannot query field"}]}')
  })
  res <- opentargets_gene_diseases("ENSG00000141510")

  expect_false(res$ok)
  expect_identical(res$status, "error")
})

test_that("resolve_disease looks an id up directly instead of searching", {
  # A search for an exact id wastes a relevance ranking on something already
  # unambiguous, and can rank the exact record below a fuzzy neighbour.
  reset_transport()
  seen <- NULL
  httr2::local_mocked_responses(function(req) {
    seen <<- req$body$data
    mock_json('{"data":{"disease":{"id":"MONDO_0018975","name":"NF1"}}}')
  })

  res <- opentargets_resolve_disease("MONDO:0018975")

  expect_true(res$ok)
  expect_true("efoId" %in% names(seen$variables))
  expect_false("queryString" %in% names(seen$variables))
  # The colon form was normalized before it went out.
  expect_identical(seen$variables$efoId, "MONDO_0018975")
})

test_that("resolve_disease searches free text", {
  reset_transport()
  seen <- NULL
  httr2::local_mocked_responses(function(req) {
    seen <<- req$body$data
    mock_json(
      '{"data":{"search":{"hits":[{"id":"MONDO_0018975","name":"NF1"}]}}}'
    )
  })

  res <- opentargets_resolve_disease("neurofibromatosis type 1")

  expect_true(res$ok)
  expect_true("q" %in% names(seen$variables))
  expect_false("efoId" %in% names(seen$variables))
  expect_match(seen$query, "queryString", fixed = TRUE)
})

test_that("blank inputs are no_data and never reach the network", {
  reset_transport()
  expect_identical(opentargets_gene_diseases("")$status, "no_data")
  expect_identical(opentargets_disease_targets("")$status, "no_data")
  expect_identical(opentargets_resolve_disease("  ")$status, "no_data")
})

# --- Known drugs -------------------------------------------------------------

test_that("the recorded known-drugs fixture parses as expected", {
  body <- read_fixture("opentargets_drugs_braf.json")
  out <- opentargets_parse_drugs(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$drug[1], "BELVARAFENIB")
  expect_identical(out$drug_id[1], "CHEMBL3977543")
  expect_identical(out$drug_type[1], "Small molecule")
  expect_identical(out$max_phase[1], "PHASE_2")
})

test_that("every disease a drug was tried against is kept", {
  # Taking the first would report one of five here, and the first is the one
  # Open Targets could not map at all.
  body <- read_fixture("opentargets_drugs_braf.json")
  out <- opentargets_parse_drugs(body)

  expect_type(out$diseases, "list")
  expect_length(out$diseases[[1]], 5)
  expect_true("melanoma" %in% out$diseases[[1]])
})

test_that("an unmapped disease falls back to the source label", {
  # disease is null on the first entry; diseaseFromSource is all there is.
  body <- read_fixture("opentargets_drugs_braf.json")
  out <- opentargets_parse_drugs(body)

  expect_identical(out$diseases[[1]][1], "extracranial solid tumours")
  expect_true(is.na(out$disease_ids[[1]][1]))
})

test_that("the clinical stage is not reformatted for display", {
  # "PHASE_2" is what Open Targets sends, and it is kept as sent.
  body <- read_fixture("opentargets_drugs_braf.json")

  expect_true(all(grepl(
    "^[A-Z_0-9]+$",
    opentargets_parse_drugs(body)$max_phase
  )))
})

test_that("a target with no known drugs is NULL", {
  expect_null(opentargets_parse_drugs(list(
    data = list(
      target = list(
        drugAndClinicalCandidates = list(count = 0, rows = list())
      )
    )
  )))
  expect_null(opentargets_parse_drugs(list()))
})

# --- Pharmacogenomics --------------------------------------------------------

test_that("the recorded pharmacogenomics fixture parses as expected", {
  body <- read_fixture("opentargets_pgx_cyp2c19.json")
  out <- opentargets_parse_pgx(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$phenotype[1], "decreased metabolism of venlafaxine")
  expect_identical(out$drugs[[1]], "venlafaxine")
})

test_that("a genotype-keyed annotation has no rsid, and that is not an error", {
  # variantRsId is null whenever the annotation is keyed on a genotype instead.
  body <- read_fixture("opentargets_pgx_cyp2c19.json")

  expect_true(is.na(opentargets_parse_pgx(body)$rsid[1]))
})

test_that("several drugs on one annotation stay separate", {
  body <- list(
    data = list(
      target = list(
        pharmacogenomics = list(
          list(
            drugs = list(
              list(drugFromSource = "venlafaxine"),
              list(drugFromSource = "citalopram"),
              list(drugFromSource = "venlafaxine")
            )
          )
        )
      )
    )
  )
  out <- opentargets_parse_pgx(body)

  expect_identical(out$drugs[[1]], c("venlafaxine", "citalopram"))
})

test_that("a gene with no pharmacogenomics is NULL", {
  # Most genes have no pharmacogenomics, so this is the usual answer.
  expect_null(opentargets_parse_pgx(list(
    data = list(
      target = list(
        pharmacogenomics = list()
      )
    )
  )))
})

# --- The client halves -------------------------------------------------------

test_that("both new queries post the Ensembl id as a variable", {
  reset_transport()
  seen <- list()
  httr2::local_mocked_responses(function(req) {
    seen[[length(seen) + 1]] <<- req$body$data
    mock_json('{"data":{"target":null}}')
  })

  opentargets_drugs("ENSG00000157764")
  opentargets_pgx("ENSG00000165841")

  expect_identical(seen[[1]]$variables$id, "ENSG00000157764")
  expect_match(seen[[1]]$query, "drugAndClinicalCandidates", fixed = TRUE)
  expect_identical(seen[[2]]$variables$id, "ENSG00000165841")
  expect_match(seen[[2]]$query, "pharmacogenomics", fixed = TRUE)
})

test_that("a blank id never reaches the network for either", {
  reset_transport()
  expect_identical(opentargets_drugs("")$status, "no_data")
  expect_identical(opentargets_pgx(NULL)$status, "no_data")
})

# --- Versioned Ensembl gene ids ----------------------------------------------

test_that("a versioned Ensembl id is sent without its version", {
  # Ensembl and VEP write ENSG00000141510.17. Open Targets knows only the bare
  # id, so the versioned one would find no target and come back as no_data.
  reset_transport()
  fixture <- read_fixture_text("opentargets_tp53.json")
  seen <- list()
  httr2::local_mocked_responses(function(req) {
    seen[[length(seen) + 1]] <<- req$body$data$variables$id
    mock_json(fixture)
  })

  res <- opentargets_gene_diseases("ENSG00000141510.17")
  opentargets_drugs("ENSG00000141510.17")
  opentargets_pgx("ENSG00000141510.17")

  expect_identical(res$status, "ok")
  expect_identical(
    unlist(seen),
    rep("ENSG00000141510", 3)
  )
  expect_match(
    biohttp::body_or_null(res)$source_url[1],
    "/evidence/ENSG00000141510/",
    fixed = TRUE
  )
})

# --- One value, not a vector -------------------------------------------------

test_that("more than one term or id is refused before any request", {
  # Without the check, a vector stops opentargets_resolve_disease() with "the
  # condition has length > 1".
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"data":{"target":null}}')
  })

  expect_error(
    opentargets_resolve_disease(c("MONDO:0018975", "asthma")),
    "one value"
  )
  expect_error(
    opentargets_gene_diseases(c("ENSG00000141510", "ENSG00000157764")),
    "one value"
  )
  expect_error(
    opentargets_disease_targets(c("MONDO_0018975", "EFO_0000508")),
    "one value"
  )
  expect_identical(calls, 0L)
})

# --- Lower-case Ensembl gene ids ---------------------------------------------

test_that("a lower-case Ensembl id is sent upper-case", {
  # Open Targets matches the id by case, so ensg00000141510 finds no target.
  reset_transport()
  fixture <- read_fixture_text("opentargets_tp53.json")
  seen <- list()
  httr2::local_mocked_responses(function(req) {
    seen[[length(seen) + 1]] <<- req$body$data$variables$id
    mock_json(fixture)
  })

  res <- opentargets_gene_diseases("ensg00000141510")
  opentargets_drugs("ensg00000141510.17")
  opentargets_pgx(" Ensg00000141510 ")

  expect_identical(res$status, "ok")
  expect_identical(unlist(seen), rep("ENSG00000141510", 3))
  expect_match(
    biohttp::body_or_null(res)$source_url[1],
    "/evidence/ENSG00000141510/",
    fixed = TRUE
  )
})

# --- An id Open Targets does not know ----------------------------------------

test_that("a gene id Open Targets does not know says so in detail", {
  # Open Targets answers an id it does not know with a null target. A known
  # gene with no associations comes back as a target with empty rows.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"data":{"target":null}}')
  })

  for (res in list(
    opentargets_gene_diseases("ENSG00000999999"),
    opentargets_drugs("ENSG00000999999"),
    opentargets_pgx("ENSG00000999999")
  )) {
    expect_identical(res$status, "no_data")
    expect_match(
      res$detail,
      "ENSG00000999999 is not a gene id Open Targets knows",
      fixed = TRUE
    )
  }
})

test_that("a disease id Open Targets does not know says so in detail", {
  # Orphanet_636 is listed in the obsoleteTerms of MONDO_0018975, and Open
  # Targets answers it with a null disease.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"data":{"disease":null}}')
  })

  res <- opentargets_disease_targets("Orphanet_636")

  expect_identical(res$status, "no_data")
  expect_match(
    res$detail,
    "Orphanet_636 is not a disease id Open Targets knows",
    fixed = TRUE
  )
})

test_that("an obsolete id written with ORPHA is named in its Orphanet form", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"data":{"disease":null}}')
  })

  res <- opentargets_disease_targets("ORPHA:636")

  expect_identical(res$status, "no_data")
  expect_identical(
    res$detail,
    "Orphanet_636 is not a disease id Open Targets knows"
  )
})

test_that("a known id with no rows keeps the plain no_data text", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    query <- req$body$data$query
    if (grepl("disease(efoId", query, fixed = TRUE)) {
      return(mock_json(paste0(
        '{"data":{"disease":{"name":"X",',
        '"associatedTargets":{"count":0,"rows":[]}}}}'
      )))
    }
    mock_json(paste0(
      '{"data":{"target":{"approvedSymbol":"X",',
      '"associatedDiseases":{"count":0,"rows":[]},',
      '"drugAndClinicalCandidates":{"count":0,"rows":[]},',
      '"pharmacogenomics":[]}}}'
    ))
  })

  expect_identical(
    opentargets_gene_diseases("ENSG00000141510")$detail,
    "no Open Targets associations for ENSG00000141510"
  )
  expect_identical(
    opentargets_drugs("ENSG00000141510")$detail,
    "no Open Targets known drugs for ENSG00000141510"
  )
  expect_identical(
    opentargets_pgx("ENSG00000141510")$detail,
    "no Open Targets pharmacogenomics for ENSG00000141510"
  )
  expect_identical(
    opentargets_disease_targets("MONDO_0018975")$detail,
    "no Open Targets targets for MONDO_0018975"
  )
})

# --- The association count ---------------------------------------------------

test_that("more diseases than rows read is ok with the numbers in detail", {
  # The fixture has 3 rows and a count of 5638.
  reset_transport()
  fixture <- read_fixture_text("opentargets_tp53.json")
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- opentargets_gene_diseases("ENSG00000141510", size = 3)

  expect_identical(res$status, "ok")
  expect_identical(nrow(biohttp::body_or_null(res)), 3L)
  expect_match(res$detail, "read 3 of 5638 associations", fixed = TRUE)
  expect_match(res$detail, "size", fixed = TRUE)
})

test_that("more targets than rows read is ok with the numbers in detail", {
  # The first two rows Open Targets sent for MONDO_0018975 with size = 2.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"data":{"disease":{"name":"neurofibromatosis type 1",',
      '"associatedTargets":{"count":1472,"rows":[',
      '{"score":0.892417129672564,',
      '"target":{"id":"ENSG00000196712","approvedSymbol":"NF1"}},',
      '{"score":0.575685475209613,',
      '"target":{"id":"ENSG00000169032","approvedSymbol":"MAP2K1"}}]}}}}'
    ))
  })

  res <- opentargets_disease_targets("MONDO_0018975", size = 2)

  expect_identical(res$status, "ok")
  expect_identical(biohttp::body_or_null(res)$symbol, c("NF1", "MAP2K1"))
  expect_match(res$detail, "read 2 of 1472 associations", fixed = TRUE)
})

test_that("a count equal to the rows read leaves detail empty", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"data":{"target":{"approvedSymbol":"X","associatedDiseases":',
      '{"count":1,"rows":[{"score":0.5,',
      '"disease":{"id":"MONDO_0018875","name":"Li-Fraumeni syndrome"}}]}}}}'
    ))
  })

  res <- opentargets_gene_diseases("ENSG00000141510")

  expect_identical(res$status, "ok")
  expect_null(res$detail)
})

# --- The size argument -------------------------------------------------------

test_that("a size outside 1 to 3000 is refused before any request", {
  # Open Targets answers a page size of 3001 with a GraphQL error.
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"data":{"target":null}}')
  })

  expect_error(
    opentargets_gene_diseases("ENSG00000141510", size = 3001),
    "size has to be between 1 and 3000"
  )
  expect_error(opentargets_gene_diseases("ENSG00000141510", size = 0), "size")
  expect_error(
    opentargets_gene_diseases("ENSG00000141510", size = c(5, 10)),
    "size"
  )
  expect_error(
    opentargets_disease_targets("MONDO_0018975", size = 3001),
    "size has to be between 1 and 3000"
  )
  expect_error(opentargets_disease_targets("MONDO_0018975", size = NA), "size")
  expect_error(
    opentargets_disease_targets("MONDO_0018975", size = "many"),
    "size"
  )
  expect_error(
    opentargets_disease_targets("MONDO_0018975", size = "3001"),
    "size"
  )
  expect_error(
    opentargets_gene_diseases("ENSG00000141510", size = TRUE),
    "size"
  )
  expect_identical(calls, 0L)
})

test_that("a size of 3000 is sent as it is", {
  reset_transport()
  fixture <- read_fixture_text("opentargets_tp53.json")
  seen <- NULL
  httr2::local_mocked_responses(function(req) {
    seen <<- req$body$data$variables$size
    mock_json(fixture)
  })

  res <- opentargets_gene_diseases("ENSG00000141510", size = 3000)

  expect_identical(res$status, "ok")
  expect_identical(seen, 3000L)
})

test_that("a size given as text is read as the number", {
  reset_transport()
  fixture <- read_fixture_text("opentargets_tp53.json")
  seen <- list()
  httr2::local_mocked_responses(function(req) {
    seen[[length(seen) + 1]] <<- req$body$data$variables$size
    mock_json(fixture)
  })

  res <- opentargets_gene_diseases("ENSG00000141510", size = "20")
  opentargets_disease_targets("MONDO_0018975", size = "1000")

  expect_identical(res$status, "ok")
  expect_identical(seen, list(20L, 1000L))
})
