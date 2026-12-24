# --- The recorded fixtures --------------------------------------------------

test_that("the recorded UniProt disease fixture parses as expected", {
  body <- read_fixture("uniprot_disease_nf1.json")
  out <- uniprot_parse_diseases(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$id[1], "DI-02396")
  expect_identical(out$name[1], "Neurofibromatosis 1")
  expect_identical(out$acronym[1], "NF1")
  expect_identical(out$mim[1], "162200")
  expect_identical(
    out$source_url[1],
    "https://www.uniprot.org/diseases/DI-02396"
  )
})

test_that("the recorded Proteins features fixture parses as expected", {
  body <- read_fixture("proteins_features_p15056.json")
  out <- uniprot_parse_features(body)

  expect_s3_class(out, "tbl_df")
  expect_true(nrow(out) > 0)
  expect_true(all(!is.na(out$begin)))
  # Sorted by start position.
  expect_true(all(diff(out$begin) >= 0))
  # Terse codes get a readable label.
  expect_true(all(out$label != "" & !is.na(out$label)))
})

# --- The causal distinction --------------------------------------------------

test_that("caused-by and may-be-involved stay separate", {
  # UniProt files both as DISEASE comments, but "caused by variants" is a
  # Mendelian claim and "may be involved in the pathogenesis" is far weaker.
  # Treating them alike promotes a speculative association to a causal one.
  causal <- list(
    comments = list(list(
      commentType = "DISEASE",
      disease = list(diseaseAccession = "DI-1", diseaseId = "A"),
      note = list(
        texts = list(list(
          value = "The disease is caused by variants affecting the gene"
        ))
      )
    ))
  )
  weak <- list(
    comments = list(list(
      commentType = "DISEASE",
      disease = list(diseaseAccession = "DI-2", diseaseId = "B"),
      note = list(
        texts = list(list(
          value = "The gene may be involved in the pathogenesis"
        ))
      )
    ))
  )

  expect_true(uniprot_parse_diseases(causal)$causal)
  expect_false(uniprot_parse_diseases(weak)$causal)
})

test_that("may be caused by is not read as causal", {
  # UniProt writes "may be caused by" when the link is not settled. The phrase
  # holds "caused by", so a plain search for that would mark it causal.
  note <- function(text) {
    list(
      comments = list(list(
        commentType = "DISEASE",
        disease = list(diseaseAccession = "DI-3", diseaseId = "C"),
        note = list(texts = list(list(value = text)))
      ))
    )
  }
  weak <- note(paste(
    "The disease may be caused by variants affecting the gene represented",
    "in this entry."
  ))
  expect_false(uniprot_parse_diseases(weak)$causal)

  # A definite claim still counts, even next to a weaker one.
  both <- note(paste(
    "The disease is caused by variants affecting the gene represented in",
    "this entry. Other forms may be caused by variants in other genes."
  ))
  expect_true(uniprot_parse_diseases(both)$causal)
})

test_that("causal is read from the first sentence of the note only", {
  # The asthma note of Q6P3S1 opens with "Disease susceptibility is
  # associated with" and says "is probably caused by" further on. The
  # deafness note of O75648 opens with "acts as a disease modifier" and then
  # says the disease "is caused by" variants in other genes.
  asthma <- uniprot_parse_diseases(read_fixture("uniprot_disease_q6p3s1.json"))
  expect_identical(asthma$name, "Asthma")
  expect_false(asthma$causal)

  trmu <- uniprot_parse_diseases(read_fixture("uniprot_disease_o75648.json"))
  expect_identical(
    trmu$name,
    c("Deafness, aminoglycoside-induced", "Liver failure, infantile, transient")
  )
  expect_identical(trmu$causal, c(FALSE, TRUE))
})

test_that("a decimal point does not end the first sentence", {
  body <- list(
    comments = list(list(
      commentType = "DISEASE",
      disease = list(diseaseAccession = "DI-4", diseaseId = "D"),
      note = list(
        texts = list(list(
          evidences = list(list(evidenceCode = "ECO:0000269")),
          value = "A 3.3-kb repeat is deleted and the disease is caused by it."
        ))
      )
    ))
  )
  expect_true(uniprot_parse_diseases(body)$causal)
})

test_that("non-disease comments are ignored", {
  body <- list(
    comments = list(
      list(commentType = "FUNCTION", texts = list(list(value = "Kinase"))),
      list(
        commentType = "DISEASE",
        disease = list(diseaseAccession = "DI-1", diseaseId = "A")
      )
    )
  )
  expect_identical(nrow(uniprot_parse_diseases(body)), 1L)
})

test_that("a disease comment naming nothing is dropped", {
  # It gives a caller nothing to ground a claim on.
  body <- list(
    comments = list(list(
      commentType = "DISEASE",
      disease = list(diseaseAccession = "", diseaseId = "")
    ))
  )
  expect_null(uniprot_parse_diseases(body))
})

test_that("a MIM cross-reference is only read when it is a MIM one", {
  body <- list(
    comments = list(list(
      commentType = "DISEASE",
      disease = list(
        diseaseAccession = "DI-1",
        diseaseId = "A",
        diseaseCrossReference = list(database = "MedGen", id = "C0027831")
      )
    ))
  )
  expect_true(is.na(uniprot_parse_diseases(body)$mim))
})

test_that("an entry with no disease comments parses to NULL", {
  expect_null(uniprot_parse_diseases(list(comments = list())))
  expect_null(uniprot_parse_diseases(list()))
})

# --- Features ----------------------------------------------------------------

test_that("no features is a zero-row tibble, not NULL", {
  # "This protein has no annotated domains" is a real answer.
  out <- uniprot_parse_features(list(features = list()))
  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 0L)
})

test_that("an unmapped feature type falls back to its own code", {
  # A new UniProt type is labelled with its own code, not NA.
  body <- list(
    features = list(
      list(type = "SOMETHING_NEW", description = "x", begin = "1", end = "2")
    )
  )
  expect_identical(uniprot_parse_features(body)$label, "SOMETHING_NEW")
})

test_that("begin and end arrive as strings and become integers", {
  body <- list(
    features = list(
      list(type = "DOMAIN", description = "K", begin = "457", end = "717")
    )
  )
  out <- uniprot_parse_features(body)

  expect_type(out$begin, "integer")
  expect_identical(out$begin, 457L)
  expect_identical(out$end, 717L)
})

test_that("features spanning a residue are selected", {
  features <- uniprot_parse_features(list(
    features = list(
      list(type = "DOMAIN", description = "Kinase", begin = "457", end = "717"),
      list(type = "SITE", description = "Active", begin = "576", end = "576")
    )
  ))

  expect_identical(nrow(uniprot_features_at(features, 600)), 1L)
  expect_identical(nrow(uniprot_features_at(features, 576)), 2L)
  expect_identical(nrow(uniprot_features_at(features, 100)), 0L)
  expect_identical(nrow(uniprot_features_at(features, NA)), 0L)
})

# --- The client half ---------------------------------------------------------

test_that("the two endpoints are labelled as the different services they are", {
  # rest.uniprot.org and the EBI Proteins API are separate services with
  # separate availability, so they get separate source labels and separate
  # circuit breakers.
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json('{"comments":[]}'))
  expect_identical(uniprot_diseases("P04637")$source, "UniProt")

  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json('{"features":[]}'))
  expect_identical(uniprot_features("P15056")$source, "EBI Proteins")
})

test_that("uniprot_diseases returns an ok envelope carrying the table", {
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "uniprot_disease_nf1.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- uniprot_diseases("P21359")

  expect_true(res$ok)
  expect_identical(biohttp::body_or_null(res)$acronym[1], "NF1")
})

test_that("blank accessions are no_data and never reach the network", {
  reset_transport()
  expect_identical(uniprot_diseases("")$status, "no_data")
  expect_identical(uniprot_features("")$status, "no_data")
})

test_that("an isoform and a versioned accession reach UniProt intact", {
  # Stripping all punctuation would send P04637-2 as P046372 and P15056.255
  # (the form VEP writes) as P15056255, and UniProt answers both with a 400.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('{"comments":[]}')
  })

  uniprot_diseases("P04637-2")
  uniprot_diseases("P15056.255")

  expect_match(urls[1], "/uniprotkb/P04637-2.json", fixed = TRUE)
  expect_match(urls[2], "/uniprotkb/P15056.json", fixed = TRUE)
})

# --- Isoform and inactive accessions ------------------------------------------

test_that("features for an isoform accession are no_data with the reason", {
  # The Proteins API answers an isoform accession with an empty feature list.
  # Returned as ok, that would read as a protein with no domains.
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "uniprot_features_isoform.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- uniprot_features("P04637-2")

  expect_identical(res$status, "no_data")
  expect_null(biohttp::body_or_null(res))
  expect_match(res$detail, "P04637-2", fixed = TRUE)
  expect_match(res$detail, "canonical accession, P04637.", fixed = TRUE)
})

test_that("no features on a canonical accession is an ok answer", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json('{"features":[]}'))

  res <- uniprot_features("P04637")

  expect_true(res$ok)
  expect_identical(nrow(biohttp::body_or_null(res)), 0L)
})

test_that("diseases for an isoform accession name the entry to ask for", {
  # UniProt answers an isoform accession with no comments, also for an entry
  # that has disease comments.
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "uniprot_disease_isoform.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- uniprot_diseases("P04637-2")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "isoform", fixed = TRUE)
  expect_match(res$detail, 'uniprot_diseases("P04637")', fixed = TRUE)
  expect_false(grepl("curates no disease", res$detail, fixed = TRUE))
})

test_that("a demerged entry names the accessions that replaced it", {
  # UniProt split P62158, a calmodulin entry, into three entries.
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "uniprot_inactive_p62158.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- uniprot_diseases("P62158")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "demerged", fixed = TRUE)
  expect_match(res$detail, "P0DP23, P0DP24, P0DP25", fixed = TRUE)
  expect_false(grepl("curates no disease", res$detail, fixed = TRUE))
})

test_that("a deleted entry gives the reason UniProt records", {
  reset_transport()
  fixture <- paste(
    readLines(
      testthat::test_path("fixtures", "uniprot_inactive_i8fbx0.json"),
      warn = FALSE
    ),
    collapse = ""
  )
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- uniprot_diseases("I8FBX0")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "deleted", fixed = TRUE)
  expect_match(res$detail, "Not part of a reference proteome", fixed = TRUE)
})

test_that("an active entry with no disease comments says so", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json('{"comments":[]}'))

  res <- uniprot_diseases("Q9BYF1")

  expect_identical(res$status, "no_data")
  expect_identical(
    res$detail,
    "UniProt curates no disease involvement for Q9BYF1"
  )
})

test_that("more than one accession is refused before any request", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json('{"comments":[]}')
  })

  expect_error(uniprot_diseases(c("P04637", "P15056")), "one value")
  expect_identical(calls, 0L)
})
