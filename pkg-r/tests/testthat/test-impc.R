# --- The recorded fixtures --------------------------------------------------

test_that("the recorded IMPC gene fixture resolves the mouse ortholog", {
  body <- read_fixture("impc_gene_nf1.json")
  out <- impc_parse_ortholog(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$mgi, "MGI:97306")
  expect_identical(out$marker_symbol, "Nf1")
})

test_that("the recorded IMPC phenotype fixture parses as expected", {
  body <- read_fixture("impc_pheno_nf1.json")
  out <- impc_parse_phenotypes(body, "MGI:97306")

  expect_s3_class(out, "tbl_df")
  expect_identical(out$allele[1], "MGI:4364806")
  expect_match(out$allele_symbol[1], "tm1a(KOMP)Wtsi", fixed = TRUE)
})

# --- One row per term, not per observation -----------------------------------

test_that("repeated observations of a term collapse to one row", {
  # IMPC reports a document per phenotype, sex, zygosity, and parameter, so the
  # fixture's 4 documents are 2 real phenotypes. Counting documents overstates
  # a gene's phenotype breadth several-fold.
  body <- read_fixture("impc_pheno_nf1.json")
  docs <- body$response$docs

  expect_length(docs, 4)
  expect_identical(nrow(impc_parse_phenotypes(body, "MGI:97306")), 2L)
})

test_that("MP and MPATH terms both count", {
  # mp_term_id carries MP terms for most phenotypes and MPATH terms for
  # pathology findings. Filtering to MP: would drop the pathology findings.
  body <- read_fixture("impc_pheno_nf1.json")
  out <- impc_parse_phenotypes(body, "MGI:97306")

  expect_setequal(out$mp_id, c("MP:0011100", "MPATH:212"))
})

test_that("a term seen in one zygosity shows that zygosity once", {
  body <- read_fixture("impc_pheno_nf1.json")
  out <- impc_parse_phenotypes(body, "MGI:97306")

  expect_identical(out$zygosity, c("homozygote", "heterozygote"))
  expect_identical(out$allele, rep("MGI:4364806", 2))
})

test_that("a term seen in several zygosities or alleles lists each value", {
  # Dbn1 has decreased total body fat amount in homozygotes of one allele and
  # in heterozygotes of another. Both belong to the term.
  body <- read_fixture("impc_pheno_dbn1.json")
  out <- impc_parse_phenotypes(body, "MGI:1931838")
  fat <- out[out$mp_id == "MP:0010025", ]

  expect_identical(nrow(out), 4L)
  expect_identical(fat$zygosity, "homozygote; heterozygote")
  expect_identical(
    fat$allele_symbol,
    "Dbn1<tm1a(KOMP)Wtsi>; Dbn1<tm1b(KOMP)Wtsi>"
  )
  expect_identical(fat$allele, "MGI:4363390; MGI:5501061")
})

test_that("joined values keep the order they were seen in, with no repeats", {
  body <- read_fixture("impc_pheno_dbn1.json")
  out <- impc_parse_phenotypes(body, "MGI:1931838")
  lethal <- out[out$mp_id == "MP:0011110", ]

  # Two alleles, both homozygote: one zygosity, and tm1b comes first.
  expect_identical(lethal$zygosity, "homozygote")
  expect_identical(
    lethal$allele_symbol,
    "Dbn1<tm1b(KOMP)Wtsi>; Dbn1<tm1a(KOMP)Wtsi>"
  )
  expect_identical(
    out$zygosity[out$mp_id == "MP:0001415"],
    "heterozygote"
  )
})

# --- Several mouse orthologs -------------------------------------------------

test_that("the phenotype columns keep their place and the gene columns come last", {
  body <- read_fixture("impc_pheno_nf1.json")
  out <- impc_parse_phenotypes(body, "MGI:97306")

  expect_named(
    out,
    c(
      "mp_id",
      "mp_name",
      "allele",
      "allele_symbol",
      "zygosity",
      "source_url",
      "mgi",
      "marker_symbol"
    )
  )
})

test_that("a human gene with several mouse orthologs gets a row for each", {
  # CES1 has eight mouse orthologs, Ces1a to Ces1h.
  body <- read_fixture("impc_gene_ces1.json")
  out <- impc_parse_ortholog(body)

  expect_identical(nrow(out), 8L)
  expect_identical(out$mgi[1], "MGI:88378")
  expect_setequal(out$marker_symbol, paste0("Ces1", letters[1:8]))
})

test_that("an ortholog document with no usable accession is left out", {
  out <- impc_parse_ortholog(list(
    response = list(
      docs = list(
        list(mgi_accession_id = "97306", marker_symbol = "Bad"),
        list(mgi_accession_id = "MGI:95420", marker_symbol = "Ces1c"),
        list(mgi_accession_id = "MGI:95420", marker_symbol = "Ces1c")
      )
    )
  ))

  expect_identical(out$mgi, "MGI:95420")
})

test_that("each phenotype row names the mouse gene it belongs to", {
  body <- read_fixture("impc_pheno_ces1.json")
  orthologs <- impc_parse_ortholog(read_fixture("impc_gene_ces1.json"))
  out <- impc_parse_phenotypes(body, orthologs$mgi)

  # Ces1g, the first ortholog, has no significant phenotype. Four of the
  # other seven have some.
  expect_setequal(out$marker_symbol, c("Ces1f", "Ces1a", "Ces1c", "Ces1d"))
  expect_identical(
    out$mgi[out$marker_symbol == "Ces1a"],
    "MGI:3648919"
  )
  expect_identical(
    out$source_url[out$marker_symbol == "Ces1a"],
    "https://www.mousephenotype.org/data/genes/MGI:3648919"
  )
})

test_that("phenotype rows are grouped by mouse gene, in ortholog order", {
  body <- read_fixture("impc_pheno_ces1.json")
  orthologs <- impc_parse_ortholog(read_fixture("impc_gene_ces1.json"))
  out <- impc_parse_phenotypes(body, orthologs$mgi)

  expect_identical(
    rle(out$marker_symbol)$values,
    c("Ces1f", "Ces1a", "Ces1c", "Ces1d")
  )
  # Ces1f has abnormal skin coloration in two documents, which is one row.
  expect_identical(rle(out$marker_symbol)$lengths, c(4L, 1L, 5L, 3L))
})

test_that("a term found in two mouse genes is a row for each gene", {
  doc <- function(mgi, symbol) {
    list(
      marker_accession_id = mgi,
      marker_symbol = symbol,
      mp_term_id = "MP:0001402",
      mp_term_name = "decreased locomotor activity",
      zygosity = "homozygote"
    )
  }
  out <- impc_parse_phenotypes(
    list(
      response = list(
        docs = list(
          doc("MGI:95420", "Ces1c"),
          doc("MGI:2142687", "Ces1f"),
          doc("MGI:95420", "Ces1c")
        )
      )
    ),
    c("MGI:95420", "MGI:2142687")
  )

  expect_identical(out$mgi, c("MGI:95420", "MGI:2142687"))
  expect_identical(out$mp_id, rep("MP:0001402", 2))
})

test_that("a document that does not name its gene takes the one accession asked for", {
  body <- list(
    response = list(
      docs = list(
        list(mp_term_id = "MP:1", mp_term_name = "x")
      )
    )
  )

  expect_identical(impc_parse_phenotypes(body, "MGI:97306")$mgi, "MGI:97306")
  expect_true(is.na(impc_parse_phenotypes(body)$mgi))
})

test_that("one phenotype query asks for every ortholog of the gene", {
  reset_transport()
  gene <- read_fixture_text("impc_gene_ces1.json")
  pheno <- read_fixture_text("impc_pheno_ces1.json")
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("genotype-phenotype", req$url, fixed = TRUE)) {
      return(mock_json(pheno))
    }
    mock_json(gene)
  })

  res <- impc_gene_phenotypes("CES1")
  out <- biohttp::body_or_null(res)

  expect_identical(res$status, "ok")
  expect_length(urls, 2)
  asked <- utils::URLdecode(urls[2])
  for (mgi in c("MGI:88378", "MGI:95420", "MGI:2142687", "MGI:3648919")) {
    expect_match(asked, paste0("\"", mgi, "\""), fixed = TRUE)
  }
  expect_length(out$mgi, 8)
  expect_identical(out$marker_symbol[1], "Ces1g")
  expect_identical(
    out$source_url[1],
    "https://www.mousephenotype.org/data/genes/MGI:88378"
  )
  expect_setequal(
    out$phenotypes$marker_symbol,
    c("Ces1f", "Ces1a", "Ces1c", "Ces1d")
  )
  expect_null(res$detail)
})

test_that("a gene with one ortholog keeps one accession and one symbol", {
  reset_transport()
  gene <- read_fixture_text("impc_gene_nf1.json")
  pheno <- read_fixture_text("impc_pheno_nf1.json")
  httr2::local_mocked_responses(function(req) {
    if (grepl("genotype-phenotype", req$url, fixed = TRUE)) {
      return(mock_json(pheno))
    }
    mock_json(gene)
  })

  out <- biohttp::body_or_null(impc_gene_phenotypes("NF1"))

  expect_identical(out$mgi, "MGI:97306")
  expect_identical(out$marker_symbol, "Nf1")
  expect_identical(
    out$source_url,
    "https://www.mousephenotype.org/data/genes/MGI:97306"
  )
  expect_identical(out$phenotypes$mgi, rep("MGI:97306", 2))
})

test_that("no phenotype for any ortholog is no_data that names them all", {
  reset_transport()
  gene <- read_fixture_text("impc_gene_ces1.json")
  httr2::local_mocked_responses(function(req) {
    if (grepl("genotype-phenotype", req$url, fixed = TRUE)) {
      return(mock_json('{"response":{"numFound":0,"docs":[]}}'))
    }
    mock_json(gene)
  })

  res <- impc_gene_phenotypes("CES1")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "MGI:88378", fixed = TRUE)
  expect_match(res$detail, "MGI:2148202", fixed = TRUE)
})

test_that("documents left unread are ok with the numbers in detail", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("genotype-phenotype", req$url, fixed = TRUE)) {
      return(mock_json(paste0(
        '{"response":{"numFound":900,"docs":[',
        '{"marker_accession_id":"MGI:97306","marker_symbol":"Nf1",',
        '"mp_term_id":"MP:1","mp_term_name":"x"}]}}'
      )))
    }
    mock_json(
      '{"response":{"docs":[{"mgi_accession_id":"MGI:97306","marker_symbol":"Nf1"}]}}'
    )
  })

  res <- impc_gene_phenotypes("NF1")

  expect_identical(res$status, "ok")
  expect_match(res$detail, "1 of 900", fixed = TRUE)
})

test_that("orthologs left unread are ok with the numbers in detail", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"response":{"numFound":250,"docs":[',
      '{"mgi_accession_id":"MGI:97306","marker_symbol":"Nf1"}]}}'
    ))
  })

  res <- impc_mouse_ortholog("NF1")

  expect_identical(res$status, "ok")
  expect_match(res$detail, "1 of 250", fixed = TRUE)
})

# --- Empty and unusable shapes -----------------------------------------------

test_that("no documents is NULL for both parsers", {
  empty <- list(response = list(docs = list()))

  expect_null(impc_parse_ortholog(empty))
  expect_null(impc_parse_phenotypes(empty))
  expect_null(impc_parse_ortholog(list()))
})

test_that("a document with no usable accession is not an ortholog", {
  # The accession is interpolated into the next Solr query, so a blank or
  # malformed one would build a query for something else entirely.
  expect_null(impc_parse_ortholog(list(
    response = list(
      docs = list(
        list(mgi_accession_id = "", marker_symbol = "Nf1")
      )
    )
  )))
  expect_null(impc_parse_ortholog(list(
    response = list(
      docs = list(
        list(mgi_accession_id = "97306")
      )
    )
  )))
})

# --- Trap: the phenotype core has no human symbol ----------------------------

test_that("the phenotype core is queried by MGI accession, never by symbol", {
  # The genotype-phenotype core carries no human_gene_symbol field. Solr does
  # not reject a query against a field it lacks, so asking it for
  # human_gene_symbol:NF1 returns 200 with zero documents, which looks the same
  # as "IMPC found no phenotype for this gene".
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("genotype-phenotype", req$url, fixed = TRUE)) {
      return(mock_json(
        '{"response":{"docs":[{"mp_term_id":"MP:1","mp_term_name":"x"}]}}'
      ))
    }
    mock_json(
      '{"response":{"docs":[{"mgi_accession_id":"MGI:97306","marker_symbol":"Nf1"}]}}'
    )
  })

  out <- biohttp::body_or_null(impc_gene_phenotypes("NF1"))

  expect_length(urls, 2)
  expect_match(urls[1], "human_gene_symbol%3ANF1")
  expect_match(urls[2], "marker_accession_id")
  expect_false(grepl("human_gene_symbol", urls[2], fixed = TRUE))
  expect_identical(out$mgi, "MGI:97306")
})

test_that("a gene with no mouse ortholog stops before the second query", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json('{"response":{"docs":[]}}')
  })

  res <- impc_gene_phenotypes("NOTAGENE")

  expect_identical(res$status, "no_data")
  expect_length(urls, 1)
})

# --- A miss is never a zero --------------------------------------------------

test_that("no significant phenotype is no_data, not a count of zero", {
  # A gene IMPC never tested and a gene tested with no significant abnormality
  # both come back empty, and the response does not separate them. Reporting
  # 0 would let an untested gene be scored as if it had been tested.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("genotype-phenotype", req$url, fixed = TRUE)) {
      return(mock_json('{"response":{"docs":[]}}'))
    }
    mock_json(
      '{"response":{"docs":[{"mgi_accession_id":"MGI:97306","marker_symbol":"Nf1"}]}}'
    )
  })

  res <- impc_gene_phenotypes("NF1")

  expect_identical(res$status, "no_data")
  expect_null(res$data)
})

# --- The Solr query ----------------------------------------------------------

test_that("a symbol is stripped before it goes into a Solr expression", {
  # A colon or a quote in the symbol would change which field is searched.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"response":{"docs":[]}}')
  })

  impc_mouse_ortholog('NF1" OR marker_symbol:*')

  # The quote, the colon, the spaces, and the wildcard are all gone, so what is
  # left cannot escape the field it is searching. The underscore survives
  # because it is a legitimate gene-symbol character.
  expect_match(url, "human_gene_symbol%3ANF1ORmarker_symbol&")
})

test_that("the symbol is sent in the case it was given", {
  # IMPC's human_gene_symbol field is case-sensitive. C9orf72 finds MGI:1920455
  # and C9ORF72 finds nothing, so upper-casing would lose every orf gene.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"response":{"docs":[]}}')
  })

  impc_mouse_ortholog("C9orf72")

  expect_match(url, "human_gene_symbol%3AC9orf72&")
})

test_that("no usable symbol never reaches the network", {
  reset_transport()
  expect_identical(impc_mouse_ortholog("")$status, "no_data")
  expect_identical(impc_gene_phenotypes(NULL)$status, "no_data")
})
