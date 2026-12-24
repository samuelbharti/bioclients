# --- Constraint parser -------------------------------------------------------

test_that("the recorded gnomAD constraint fixture parses to the expected values", {
  body <- read_fixture("gnomad_constraint_braf.json")
  out <- gnomad_parse_constraint(body, "BRAF")

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 1L)
  expect_identical(out$symbol, "BRAF")
  expect_equal(out$loeuf, 0.23234095358685583)
  expect_equal(out$oe_lof, 0.1529742462665005)
  expect_equal(out$mis_z, 5.520263159451872)
  expect_equal(out$syn_z, 1.0194537642329518)
  expect_equal(out$lof_z, 7.348724683473751)
  expect_equal(out$oe_mis, 0.5772130672664564)
  expect_true(out$pli > 0.999)
})

test_that("loeuf is gnomAD's oe_lof_upper", {
  # Callers know this number as LOEUF, and the API serves it as oe_lof_upper.
  # A rename of the column would break every caller that reads `loeuf`.
  body <- read_fixture("gnomad_constraint_braf.json")
  raw <- body$data$gene$gnomad_constraint$oe_lof_upper
  expect_equal(gnomad_parse_constraint(body, "BRAF")$loeuf, raw)
})

test_that("a gene with no constraint block parses to NULL", {
  body <- list(data = list(gene = list(gnomad_constraint = NULL)))
  expect_null(gnomad_parse_constraint(body, "NOSUCH"))
})

# --- Query types -------------------------------------------------------------

test_that("frequency and constraint are separate entry points", {
  # Constraint and frequency answer different questions, so neither is folded
  # into the other.
  expect_true(is.function(gnomad_constraint))
  expect_true(is.function(gnomad_frequency))
  expect_false(identical(gnomad_constraint, gnomad_frequency))
})

# --- Populations -------------------------------------------------------------

test_that("exome and genome counts are summed per ancestry", {
  out <- gnomad_parse_populations(
    list(list(id = "nfe", ac = 3, an = 1000)),
    list(list(id = "nfe", ac = 1, an = 500))
  )
  expect_identical(nrow(out), 1L)
  expect_equal(out$ac, 4)
  expect_equal(out$an, 1500)
  expect_equal(out$af, 4 / 1500)
})

test_that("sex splits are dropped so each ancestry appears once", {
  # Keeping nfe_XX alongside nfe would double-count the same samples and put two
  # bars where there should be one.
  out <- gnomad_parse_populations(
    list(
      list(id = "nfe", ac = 3, an = 1000),
      list(id = "nfe_XX", ac = 2, an = 500),
      list(id = "XY", ac = 1, an = 500)
    ),
    NULL
  )
  expect_identical(out$pop, "nfe")
  expect_equal(out$ac, 3)
})

test_that("populations are sorted by frequency, most common first", {
  out <- gnomad_parse_populations(
    list(
      list(id = "nfe", ac = 1, an = 1000),
      list(id = "eas", ac = 50, an = 1000)
    ),
    NULL
  )
  expect_identical(out$pop, c("eas", "nfe"))
})

test_that("an ancestry with no called alleles is dropped, not divided by zero", {
  out <- gnomad_parse_populations(list(list(id = "nfe", ac = 0, an = 0)), NULL)
  expect_null(out)
})

test_that("codes get their display label", {
  out <- gnomad_parse_populations(list(list(id = "asj", ac = 1, an = 10)), NULL)
  expect_identical(out$label, "Ashkenazi Jewish")
})

test_that("the oth group is kept, labelled Other", {
  # A gnomad_r2_1 reply for TP53 p.Pro72Arg at its GRCh37 position, with the
  # subgroups trimmed out of the population arrays. The gnomad_r2 datasets,
  # gnomad_r3 and exac call the samples with no assigned group `oth`, and
  # gnomad_r4 calls them `remaining`.
  body <- read_fixture("gnomad_variant_r2_1.json")
  out <- gnomad_parse_frequency(body, "gnomad_r2_1")$populations

  expect_setequal(
    out$pop,
    c("afr", "amr", "asj", "eas", "fin", "nfe", "oth", "sas")
  )
  oth <- out[out$pop == "oth", ]
  expect_identical(oth$label, "Other")
  # Exome and genome counts summed, and the oth_XX and oth_XY splits left out.
  expect_equal(oth$ac, 4253 + 746)
  expect_equal(oth$an, 6096 + 1082)
})

test_that("the oth bucket never becomes grpmax", {
  # gnomAD leaves the samples with no assigned group out of its group
  # maximum, under either name.
  variant <- list(
    exome = list(
      populations = list(
        list(id = "oth", ac = 50, an = 100),
        list(id = "nfe", ac = 1, an = 100)
      )
    )
  )
  out <- gnomad_variant_row(variant, "x")

  expect_identical(out$grpmax_id, "nfe")
  expect_equal(out$grpmax_af, 0.01)

  body <- read_fixture("gnomad_variant_r2_1.json")
  expect_identical(
    gnomad_parse_variant(body, "17-7579472-G-C")$grpmax_id,
    "nfe"
  )
})

# --- Frequency ---------------------------------------------------------------

test_that("a variant response parses into the frequency record", {
  body <- list(
    data = list(
      variant = list(
        variant_id = "7-140753336-A-T",
        exome = list(af = 0.001, ac = 2, an = 2000),
        genome = NULL
      )
    )
  )
  out <- gnomad_parse_frequency(body)

  expect_identical(out$variant_id, "7-140753336-A-T")
  expect_equal(out$exome$ac, 2)
  expect_null(out$genome)
})

test_that("a missing variant parses to NULL", {
  expect_null(gnomad_parse_frequency(list(data = list(variant = NULL))))
})

# --- The aliased batch -------------------------------------------------------

test_that("aliased results map back by index, in input order", {
  body <- list(
    data = list(
      g1 = list(symbol = "BRAF", gnomad_constraint = list(oe_lof_upper = 0.23)),
      g2 = list(symbol = "TP53", gnomad_constraint = list(oe_lof_upper = 0.55))
    )
  )
  out <- gnomad_parse_constraints(body, c("BRAF", "TP53"))

  expect_identical(out$symbol, c("BRAF", "TP53"))
  expect_equal(out$loeuf, c(0.23, 0.55))
})

test_that("a gene with no constraint keeps its row instead of shifting", {
  body <- list(
    data = list(
      g1 = list(symbol = "BRAF", gnomad_constraint = list(oe_lof_upper = 0.23)),
      g2 = NULL,
      g3 = list(symbol = "EGFR", gnomad_constraint = list(oe_lof_upper = 0.11))
    )
  )
  out <- gnomad_parse_constraints(body, c("BRAF", "MISSING", "EGFR"))

  expect_identical(nrow(out), 3L)
  expect_identical(out$symbol, c("BRAF", "MISSING", "EGFR"))
  expect_true(is.na(out$loeuf[2]))
  expect_equal(out$loeuf[3], 0.11)
})

test_that("the chunk size stays under gnomAD's query cost cap", {
  # gnomAD caps the query cost of each request at 25, and each alias costs
  # one. A chunk over the cap fails with an error that reads like rate
  # limiting.
  expect_lte(GNOMAD_CHUNK, 25)
})

# --- The client half ---------------------------------------------------------

test_that("gnomad_constraint returns an ok envelope carrying the table", {
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_constraint_braf.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    mock_json(paste(fixture, collapse = ""))
  })

  res <- gnomad_constraint("BRAF")

  expect_true(res$ok)
  expect_identical(res$source, "gnomAD")
  expect_equal(biohttp::body_or_null(res)$loeuf, 0.23234095358685583)
})

test_that("a GraphQL errors array inside a 200 is a failure", {
  # This is the trap GraphQL sets: the HTTP status says 200 and the body says
  # the query failed. Treating the 200 as success returns an empty result that
  # looks like "no data" instead of "your query was wrong".
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"errors":[{"message":"Cannot query field"}]}')
  })

  res <- gnomad_constraint("BRAF")

  expect_false(res$ok)
  expect_identical(res$status, "error")
})

test_that("a blank symbol is no_data and never reaches the network", {
  reset_transport()
  expect_identical(gnomad_constraint("")$status, "no_data")
  expect_identical(gnomad_frequency("")$status, "no_data")
})

test_that("an absent gene is no_data that names it, not an error", {
  # gnomAD answers an unknown symbol with a 200, a null gene and
  # "Gene not found" in errors. That is an answer, not a failed query.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"errors":[{"message":"Gene not found"}],"data":{"gene":null}}')
  })

  res <- gnomad_constraint("NOSUCHGENE")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "NOSUCHGENE", fixed = TRUE)
})

test_that("an absent rsID is no_data that names it, not an error", {
  # The real reply for rs999999999999.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(
      '{"errors":[{"message":"Variant not found"}],"data":{"variant":null}}'
    )
  })

  res <- gnomad_frequency("rs999999999999")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "rs999999999999", fixed = TRUE)
})

# --- The batched constraint client -------------------------------------------

test_that("an unknown gene in a batch is a row of NA, not a blank chunk", {
  # gnomAD answers an unknown symbol in an aliased query with a 200, that
  # alias null, and "Gene not found" in errors. The other genes in the chunk
  # still answered, and one typo may not blank them.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"errors":[{"message":"Gene not found"}],',
      '"data":{"g1":{"symbol":"BRAF",',
      '"gnomad_constraint":{"pli":1,"oe_lof_upper":0.23}},',
      '"g2":null}}'
    ))
  })

  res <- gnomad_constraints(c("BRAF", "NOSUCHGENE"))

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$symbol, c("BRAF", "NOSUCHGENE"))
  expect_equal(out$loeuf[1], 0.23)
  expect_true(is.na(out$loeuf[2]))
  expect_identical(out$status, c("ok", "ok"))
})

test_that("a repeated symbol is sent once and every row gets its answer", {
  reset_transport()
  queries <- character()
  httr2::local_mocked_responses(function(req) {
    queries <<- c(queries, req$body$data$query)
    mock_json(paste0(
      '{"data":{"g1":{"symbol":"BRAF",',
      '"gnomad_constraint":{"oe_lof_upper":0.23}},',
      '"g2":{"symbol":"TP53","gnomad_constraint":{"oe_lof_upper":0.42}}}}'
    ))
  })

  res <- gnomad_constraints(c("BRAF", "TP53", "BRAF", " BRAF ", "TP53"))

  expect_length(queries, 1)
  aliases <- regmatches(queries, gregexpr("g[0-9]+: gene\\(", queries))[[1]]
  expect_identical(aliases, c("g1: gene(", "g2: gene("))
  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$symbol, c("BRAF", "TP53", "BRAF", "BRAF", "TP53"))
  expect_equal(out$loeuf, c(0.23, 0.42, 0.23, 0.23, 0.42))
  expect_identical(out$status, rep("ok", 5))
})

test_that("a gene gnomAD answers with another message is an error row", {
  # The real reply to a request for BRAF and for a gene with an empty symbol:
  # BRAF has data, and the second alias is null with "One of 'gene_id' or
  # 'gene_symbol' is required" in errors. That is no "Gene not found".
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_constraints_alias_error.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    mock_json(paste(fixture, collapse = ""))
  })

  res <- gnomad_constraints(c("BRAF", "TP53", "BRAF"))

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$symbol, c("BRAF", "TP53", "BRAF"))
  expect_equal(out$loeuf, c(0.232340953586856, NA, 0.232340953586856))
  expect_identical(out$status, c("ok", "error", "ok"))
  expect_match(res$detail, "1 of 3 rows", fixed = TRUE)
  expect_match(
    res$detail,
    "\"One of 'gene_id' or 'gene_symbol' is required\"",
    fixed = TRUE
  )
})

test_that("a batch where every gene sent is an error row is an error envelope", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"errors":[{"message":"Internal server error"},',
      '{"message":"Internal server error"}],',
      '"data":{"g1":null,"g2":null}}'
    ))
  })

  res <- gnomad_constraints(c("BRAF", "TP53", ""))

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$source, "gnomAD")
  expect_match(res$detail, '"Internal server error"', fixed = TRUE)
})

test_that("a batch answered with not-found messages only has no detail", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"errors":[{"message":"Gene not found"}],',
      '"data":{"g1":{"symbol":"BRAF",',
      '"gnomad_constraint":{"pli":1,"oe_lof_upper":0.23}},',
      '"g2":null}}'
    ))
  })

  res <- gnomad_constraints(c("BRAF", "NOSUCHGENE"))

  expect_identical(biohttp::body_or_null(res)$status, c("ok", "ok"))
  expect_null(res$detail)
})

test_that("a failed constraint chunk yields NA rows with its status", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    query <- req$body$data$query
    if (grepl('"TP53"', query, fixed = TRUE)) {
      return(httr2::response(status_code = 500))
    }
    symbol <- sub('.*gene_symbol: "([^"]+)".*', "\\1", query)
    mock_json(sprintf(
      paste0(
        '{"data":{"g1":{"symbol":"%s",',
        '"gnomad_constraint":{"oe_lof_upper":0.5}}}}'
      ),
      symbol
    ))
  })

  res <- gnomad_constraints(c("BRAF", "TP53", "EGFR", ""), chunk_size = 1)

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(nrow(out), 4L)
  expect_equal(out$loeuf, c(0.5, NA, 0.5, NA))
  # The blank entry was never sent.
  expect_identical(out$status, c("ok", "error", "ok", "no_data"))
  reset_transport()
})

test_that("a gnomAD outage comes back as the failing envelope, not ok", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 503)
  })

  constraints <- gnomad_constraints(c("BRAF", "TP53"))
  reset_transport()
  frequencies <- gnomad_frequencies(c("1-1-A-T", "2-2-C-G"))

  for (res in list(constraints, frequencies)) {
    expect_false(res$ok)
    expect_identical(res$status, "error")
    expect_identical(res$source, "gnomAD")
  }
  reset_transport()
})

test_that("a query error in every chunk comes back as the failing envelope", {
  # A 200 with errors and no data at all is a failed chunk.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"errors":[{"message":"Cannot query field"}]}')
  })

  expect_identical(gnomad_constraints(c("BRAF", "TP53"))$status, "error")
  expect_identical(
    gnomad_frequencies(c("1-1-A-T", "2-2-C-G"))$status,
    "error"
  )
})

test_that("a chunk size over gnomAD's cost cap is refused before any request", {
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json('{"data":{}}')
  })

  expect_error(
    gnomad_constraints("BRAF", chunk_size = 26),
    "chunk_size has to be between 1 and 25"
  )
  expect_error(gnomad_constraints("BRAF", chunk_size = 0), "chunk_size")
  expect_error(
    gnomad_frequencies("1-1-A-T", chunk_size = 26),
    "chunk_size has to be between 1 and 25"
  )
  expect_false(called)
})

# --- Frequency by variant id -------------------------------------------------

test_that("a variant id is chrom-pos-ref-alt without a chr prefix", {
  expect_identical(
    gnomad_variant_id("1", 55516888, "G", "GA"),
    "1-55516888-G-GA"
  )
  expect_identical(
    gnomad_variant_id("chr1", 55516888, "g", "ga"),
    "1-55516888-G-GA"
  )
  expect_identical(
    gnomad_variant_id(
      c("17", "chrX"),
      c(7676154, 10),
      c("G", "A"),
      c("C", "T")
    ),
    c("17-7676154-G-C", "X-10-A-T")
  )
})

test_that("the recorded present variant parses to the expected row", {
  # A gnomAD reply for TP53 p.Pro72Arg, with the HGDP and 1000 Genomes
  # subsets trimmed out of the population arrays.
  body <- read_fixture("gnomad_variant_present.json")
  out <- gnomad_parse_variant(body, "17-7676154-G-C")

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 1L)
  expect_identical(out$variant_id, "17-7676154-G-C")
  expect_identical(out$rsid, "rs1042522")
  expect_equal(out$exome_af, 0.7163184765845761)
  expect_equal(out$exome_ac, 1046941)
  expect_equal(out$exome_an, 1461558)
  expect_equal(out$exome_nhomalt, 380188)
  expect_equal(out$genome_af, 0.626776035)
  expect_equal(out$genome_ac, 95285)
  expect_equal(out$genome_an, 152024)
  expect_equal(out$genome_nhomalt, 31776)
  expect_equal(out$faf95, 0.74639068)
  expect_identical(out$faf95_pop, "nfe")
  # An empty filters array means the site passed.
  expect_true(is.na(out$filters))
})

test_that("nhomalt is gnomAD's homozygote_count", {
  body <- read_fixture("gnomad_variant_present.json")
  expect_equal(
    gnomad_parse_variant(body)$exome_nhomalt,
    body$data$variant$exome$homozygote_count
  )
})

test_that("grpmax is the top eligible group over summed exome and genome counts", {
  body <- read_fixture("gnomad_variant_present.json")
  out <- gnomad_parse_variant(body, "17-7676154-G-C")
  pops <- gnomad_parse_populations(
    body$data$variant$exome$populations,
    body$data$variant$genome$populations
  )
  eligible <- pops[!(pops$pop %in% GNOMAD_GRPMAX_EXCLUDED), ]

  expect_identical(out$grpmax_id, eligible$pop[1])
  expect_equal(out$grpmax_af, eligible$af[1])
  expect_equal(out$grpmax_an, eligible$an[1])
  expect_identical(out$grpmax_id, "nfe")
})

test_that("a bottlenecked group never becomes grpmax", {
  # grpmax exists to leave out Finnish and Ashkenazi founder effects. A rarity
  # filter reading a Finnish-only frequency as the group maximum would call a
  # globally rare variant common.
  variant <- list(
    exome = list(
      populations = list(
        list(id = "fin", ac = 50, an = 100),
        list(id = "nfe", ac = 1, an = 100)
      )
    )
  )
  out <- gnomad_variant_row(variant, "x")

  expect_identical(out$grpmax_id, "nfe")
  expect_equal(out$grpmax_af, 0.01)
})

test_that("faf95 is the higher of the two sample sets, with its group", {
  variant <- list(
    exome = list(faf95 = list(popmax = 0.01, popmax_population = "afr")),
    genome = list(faf95 = list(popmax = 0.02, popmax_population = "eas"))
  )
  out <- gnomad_variant_row(variant, "x")

  expect_equal(out$faf95, 0.02)
  expect_identical(out$faf95_pop, "eas")
})

test_that("filters from both sample sets are joined", {
  variant <- list(
    exome = list(filters = list("AC0")),
    genome = list(filters = list("AS_VQSR", "AC0"))
  )
  expect_identical(gnomad_variant_row(variant, "x")$filters, "AC0;AS_VQSR")
})

test_that("the recorded absent variant parses to NULL", {
  # gnomAD answers a variant it has never seen with a 200, a null variant and
  # a "Variant not found" entry in errors.
  body <- read_fixture("gnomad_variant_absent.json")

  expect_null(gnomad_parse_variant(body, "17-7676154-G-GTTTTT"))
  expect_identical(body$errors[[1]]$message, "Variant not found")
})

test_that("a variant with only one sample set fills the other with NA", {
  body <- list(
    data = list(
      variant = list(
        variant_id = "x",
        genome = list(af = 0.5, ac = 1, an = 2, homozygote_count = 0)
      )
    )
  )
  out <- gnomad_parse_variant(body, "x")

  expect_true(is.na(out$exome_af))
  expect_equal(out$genome_af, 0.5)
  expect_true(is.na(out$rsid))
  expect_true(is.na(out$grpmax_af))
})

# --- The aliased variant batch -----------------------------------------------

test_that("aliased variants map back by index, with NA for an absent one", {
  present <- read_fixture("gnomad_variant_present.json")$data$variant
  body <- list(
    errors = list(list(message = "Variant not found")),
    data = list(v1 = NULL, v2 = present)
  )
  out <- gnomad_parse_variants(body, c("17-7676154-G-GTTTTT", "17-7676154-G-C"))

  expect_identical(nrow(out), 2L)
  expect_identical(out$variant_id, c("17-7676154-G-GTTTTT", "17-7676154-G-C"))
  expect_true(is.na(out$exome_af[1]))
  expect_identical(out$rsid[2], "rs1042522")
})

test_that("the variant alias query names one alias per id", {
  query <- gnomad_variant_alias_query(c("1-1-A-T", "2-2-C-G"), "gnomad_r4")

  expect_match(
    query,
    'v1: variant(variantId: "1-1-A-T", dataset: gnomad_r4)',
    fixed = TRUE
  )
  expect_match(
    query,
    'v2: variant(variantId: "2-2-C-G", dataset: gnomad_r4)',
    fixed = TRUE
  )
  expect_match(query, "homozygote_count", fixed = TRUE)
})

test_that("Variant not found is an answer, anything else in errors is a failure", {
  not_found <- biohttp::status_ok(
    data = list(errors = list(list(message = "Variant not found"))),
    source = "gnomAD"
  )
  expect_null(gnomad_variant_error(not_found))

  bad <- biohttp::status_ok(
    data = list(
      errors = list(
        list(message = "Variant not found"),
        list(
          message = "Query is too expensive (26). Maximum allowed cost is 25."
        )
      )
    ),
    source = "gnomAD"
  )
  expect_identical(gnomad_variant_error(bad)$status, "error")
})

test_that("Gene not found is an answer too", {
  not_found <- biohttp::status_ok(
    data = list(errors = list(list(message = "Gene not found"))),
    source = "gnomAD"
  )
  expect_null(gnomad_variant_error(not_found))
})

test_that("exac is on GRCh37, like the gnomad_r2 datasets", {
  expect_identical(gnomad_dataset_genome("exac"), "GRCh37")
  expect_identical(gnomad_dataset_genome("gnomad_r2_1"), "GRCh37")
  expect_identical(gnomad_dataset_genome("gnomad_r4"), "GRCh38")

  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json('{"data":{"variant":null}}')
  })
  res <- gnomad_frequency_by_id("17-7676154-G-C", dataset = "exac")
  expect_identical(res$status, "no_data")
  expect_false(called)
})

# --- The client half ---------------------------------------------------------

test_that("gnomad_frequency_by_id returns an ok envelope carrying the row", {
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_variant_present.json"),
    warn = FALSE
  )
  sent <- NULL
  httr2::local_mocked_responses(function(req) {
    sent <<- req$body$data
    mock_json(paste(fixture, collapse = ""))
  })

  res <- gnomad_frequency_by_id("17-7676154-G-C")

  expect_true(res$ok)
  expect_identical(res$source, "gnomAD")
  expect_identical(biohttp::body_or_null(res)$rsid, "rs1042522")
  expect_match(sent$query, "variantId: $id", fixed = TRUE)
  expect_match(sent$query, "dataset: gnomad_r4", fixed = TRUE)
  expect_identical(sent$variables$id, "17-7676154-G-C")
})

test_that("gnomad_frequency_by_id trims spaces from its id", {
  # gnomAD answers " 17-7676154-G-C " with "Invalid variant ID".
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_variant_present.json"),
    warn = FALSE
  )
  sent <- NULL
  httr2::local_mocked_responses(function(req) {
    sent <<- req$body$data
    mock_json(paste(fixture, collapse = ""))
  })

  res <- gnomad_frequency_by_id(" 17-7676154-G-C ")

  expect_identical(sent$variables$id, "17-7676154-G-C")
  expect_true(res$ok)
  expect_identical(biohttp::body_or_null(res)$variant_id, "17-7676154-G-C")
})

test_that("a mitochondrial id is no_data with the reason, and is never sent", {
  # gnomAD keeps mitochondrial variants in a separate table. The variant
  # query answers "Variant not found" for M-3243-A-G, which that table has.
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json(
      '{"errors":[{"message":"Variant not found"}],"data":{"variant":null}}'
    )
  })

  for (id in c("M-3243-A-G", "MT-3243-A-G", "chrM-3243-A-G", " m-3243-a-g")) {
    res <- gnomad_frequency_by_id(id)
    expect_identical(res$status, "no_data")
    expect_match(res$detail, "mitochondrial variant", fixed = TRUE)
    expect_match(res$detail, "separate table", fixed = TRUE)
  }
  expect_false(called)
})

test_that("an absent variant is no_data, not an error", {
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_variant_absent.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    mock_json(paste(fixture, collapse = ""))
  })

  res <- gnomad_frequency_by_id("17-7676154-G-GTTTTT")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "no record", fixed = TRUE)
})

test_that("a dataset on the other assembly is refused before any request", {
  reset_transport()
  res <- gnomad_frequency_by_id("17-7676154-G-C", reference_genome = "GRCh37")
  expect_identical(res$status, "no_data")
  expect_identical(
    gnomad_frequencies("17-7676154-G-C", dataset = "gnomad_r2_1")$status,
    "no_data"
  )
})

test_that("a blank id is no_data and never reaches the network", {
  reset_transport()
  expect_identical(gnomad_frequency_by_id("")$status, "no_data")
  expect_identical(gnomad_frequencies(c("", NA))$status, "no_data")
})

# A mock gnomAD that answers an aliased variant query the way the live API
# does: the recorded TP53 variant under its alias, and for any other id a null
# alias plus a "Variant not found" entry in errors, all in one 200. Every
# query it gets is kept in `seen$queries`.
gnomad_variant_mock <- function(seen) {
  present <- read_fixture("gnomad_variant_present.json")$data$variant
  function(req) {
    query <- req$body$data$query
    seen$queries <- c(seen$queries, query)
    ids <- regmatches(query, gregexpr('variantId: "[^"]+"', query))[[1]]
    ids <- sub('variantId: "([^"]+)"', "\\1", ids)
    data <- list()
    errors <- list()
    for (i in seq_along(ids)) {
      alias <- paste0("v", i)
      if (identical(ids[i], "17-7676154-G-C")) {
        data[[alias]] <- present
      } else {
        data[alias] <- list(NULL)
        errors <- c(errors, list(list(message = "Variant not found")))
      }
    }
    body <- list(data = data)
    if (length(errors) > 0) {
      body$errors <- errors
    }
    mock_json(jsonlite::toJSON(body, auto_unbox = TRUE, null = "null"))
  }
}

test_that("gnomad_frequencies chunks, batches by alias and keeps input order", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$queries <- character()
  httr2::local_mocked_responses(gnomad_variant_mock(seen))

  ids <- c("1-1-A-T", "17-7676154-G-C", "2-2-C-G")
  res <- gnomad_frequencies(ids, chunk_size = 2)

  expect_true(res$ok)
  expect_length(seen$queries, 2)
  out <- biohttp::body_or_null(res)
  expect_identical(out$variant_id, ids)
  expect_identical(out$rsid, c(NA, "rs1042522", NA))
  expect_identical(out$status, rep("ok", 3))
})

test_that("variant ids are trimmed and checked before they are sent", {
  # An id with a leading space gets "Invalid variant ID" from gnomAD, and an
  # id with a quote in it would be pasted into the query text as it stands.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$queries <- character()
  httr2::local_mocked_responses(gnomad_variant_mock(seen))

  ids <- c(
    " 17-7676154-G-C ",
    '1-1-A-T", dataset: gnomad_r2_1) { variant_id } x: variant(variantId: "',
    "17-7676154-G",
    "1-1-A-T"
  )
  res <- gnomad_frequencies(ids)

  expect_true(res$ok)
  expect_length(seen$queries, 1)
  expect_match(seen$queries, 'variantId: "17-7676154-G-C"', fixed = TRUE)
  expect_false(grepl("gnomad_r2_1", seen$queries, fixed = TRUE))
  expect_false(grepl("17-7676154-G\"", seen$queries, fixed = TRUE))
  out <- biohttp::body_or_null(res)
  expect_identical(nrow(out), 4L)
  expect_identical(out$rsid, c("rs1042522", NA, NA, NA))
  expect_identical(out$status, c("ok", "no_data", "no_data", "ok"))
})

test_that("a variant gnomAD answers with another message is an error row", {
  # The reply gnomAD gave to 17-7676154-G-C and 99-100-A-T in one request:
  # the first has data, and the second is null with "Invalid variant ID" in
  # errors. An id on chromosome 99 is no longer sent, so the reply stands
  # here for any message other than "Variant not found" next to data. A row
  # with such a message cannot read as a variant gnomAD has no record of.
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_variants_alias_error.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    mock_json(paste(fixture, collapse = ""))
  })

  res <- gnomad_frequencies(c("17-7676154-G-C", "1-1-A-T"))

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$variant_id, c("17-7676154-G-C", "1-1-A-T"))
  expect_identical(out$rsid, c("rs1042522", NA))
  expect_identical(out$status, c("ok", "error"))
  expect_match(res$detail, "1 of 2 rows", fixed = TRUE)
  expect_match(res$detail, '"Invalid variant ID"', fixed = TRUE)
})

test_that("with mixed messages every variant without data is an error row", {
  # The reply gnomAD gave to a present variant, an absent one and
  # 99-100-A-T. gnomAD sends only a message for each error, with no path, and
  # lists "Invalid variant ID" (the third alias) before "Variant not found"
  # (the second). Nothing says which of the two null aliases got which
  # message. The reply stands here for the answer to three ids that are sent.
  reset_transport()
  body <- read_fixture("gnomad_variants_alias_mixed.json")
  expect_identical(
    vapply(body$errors, function(e) e$message, character(1)),
    c("Invalid variant ID", "Variant not found")
  )
  expect_identical(lengths(body$errors), c(1L, 1L))
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_variants_alias_mixed.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    mock_json(paste(fixture, collapse = ""))
  })

  ids <- c("17-7676154-G-C", "17-7676154-G-GTTTTT", "1-1-A-T")
  res <- gnomad_frequencies(ids)

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$variant_id, ids)
  expect_identical(out$status, c("ok", "error", "error"))
  expect_identical(out$rsid, c("rs1042522", NA, NA))
  expect_match(res$detail, "2 of 3 rows", fixed = TRUE)
  expect_match(res$detail, '"Invalid variant ID"', fixed = TRUE)
})

test_that("more messages than empty aliases fails every row of the request", {
  # A message that belongs to no empty alias came from inside an alias that
  # has data, and nothing says which one, so no row of the request is kept.
  # The second request is answered, so the call still returns its table.
  skip_if_not_installed("jsonlite")
  reset_transport()
  present <- read_fixture("gnomad_variant_present.json")$data$variant
  seen <- new.env()
  seen$queries <- character()
  answer <- gnomad_variant_mock(seen)
  httr2::local_mocked_responses(function(req) {
    if (grepl("2-2-C-G", req$body$data$query, fixed = TRUE)) {
      return(answer(req))
    }
    body <- list(
      errors = list(
        list(message = "Variant not found"),
        list(message = "Internal server error")
      ),
      data = list(v1 = present, v2 = NULL)
    )
    mock_json(jsonlite::toJSON(body, auto_unbox = TRUE, null = "null"))
  })

  res <- gnomad_frequencies(
    c("17-7676154-G-C", "1-1-A-T", "2-2-C-G"),
    chunk_size = 2
  )

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(out$status, c("error", "error", "ok"))
  expect_identical(out$rsid, rep(NA_character_, 3))
  expect_true(all(is.na(out$exome_af)))
  expect_match(res$detail, "2 of 3 rows", fixed = TRUE)
  expect_match(res$detail, '"Internal server error"', fixed = TRUE)
})

test_that("a batch where every variant sent is an error row is an error envelope", {
  # gnomAD answers 200 with every alias null and a fault for each. An ok
  # envelope full of error rows would hide an outage.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json(paste0(
      '{"errors":[{"message":"Internal server error"},',
      '{"message":"Internal server error"}],',
      '"data":{"v1":null,"v2":null}}'
    ))
  })

  res <- gnomad_frequencies(c("17-7676154-G-C", "1-1-A-T"))
  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$source, "gnomAD")
  expect_match(res$detail, '"Internal server error"', fixed = TRUE)

  # Ids that were never sent do not make it an answered call.
  reset_transport()
  res <- gnomad_frequencies(c("M-3243-A-G", "17-7676154-G-C", "1-1-A-T", "x"))
  expect_identical(res$status, "error")
})

test_that("a failed request next to a request of error rows is an error envelope", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("2-2-C-G", req$body$data$query, fixed = TRUE)) {
      return(httr2::response(status_code = 503))
    }
    mock_json(
      '{"errors":[{"message":"Internal server error"}],"data":{"v1":null}}'
    )
  })

  res <- gnomad_frequencies(c("1-1-A-T", "2-2-C-G"), chunk_size = 1)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_match(res$detail, '"Internal server error"', fixed = TRUE)
  reset_transport()
})

test_that("an error row inside an answered request is counted next to mitochondrial ids", {
  reset_transport()
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_variants_alias_error.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    mock_json(paste(fixture, collapse = ""))
  })

  res <- gnomad_frequencies(
    c("M-3243-A-G", "17-7676154-G-C", "1-1-A-T", "1-1-A-T")
  )

  out <- biohttp::body_or_null(res)
  expect_identical(out$status, c("no_data", "ok", "error", "error"))
  expect_match(res$detail, "mitochondrial variant ids not looked up: 1")
  # The repeated id is two rows.
  expect_match(res$detail, "2 of 4 rows", fixed = TRUE)
  # Two notes, each a sentence of its own.
  expect_match(res$detail, "does not read. 2 of 4 rows", fixed = TRUE)
  expect_match(res$detail, "[.]$")
})

test_that("the errors of an answered chunk are read against its empty aliases", {
  chunk <- function(errors, data) {
    biohttp::status_ok(
      data = list(
        errors = lapply(errors, function(message) list(message = message)),
        data = data
      ),
      source = "gnomAD"
    )
  }
  filled <- list(variant_id = "x")

  # Not-found messages only: an answer, and nothing fails.
  none <- gnomad_alias_errors(
    chunk(c("Variant not found", "Gene not found"), list(v1 = filled)),
    "v",
    3
  )
  expect_identical(none$failed, integer())
  expect_null(none$message)
  expect_identical(
    gnomad_alias_errors(chunk(character(), list(v1 = filled)), "v", 1)$failed,
    integer()
  )

  # One message for each empty alias: the empty ones fail.
  some <- gnomad_alias_errors(
    chunk(c("Variant not found", "Timeout"), list(v1 = filled)),
    "v",
    3
  )
  expect_identical(some$failed, c(2L, 3L))
  expect_identical(some$message, "Timeout")

  # A message left over after the empty aliases: every alias fails.
  all <- gnomad_alias_errors(
    chunk(c("Timeout", "Timeout"), list(v1 = filled, v2 = filled)),
    "v",
    3
  )
  expect_identical(all$failed, 1:3)
  expect_identical(all$message, "Timeout")

  # An error entry with no message is a failure too.
  blank <- biohttp::status_ok(
    data = list(errors = list(list()), data = list(v1 = filled)),
    source = "gnomAD"
  )
  expect_identical(gnomad_alias_errors(blank, "v", 2)$failed, 2L)
})

test_that("a failed variant chunk yields NA rows with its status", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$queries <- character()
  answer <- gnomad_variant_mock(seen)
  httr2::local_mocked_responses(function(req) {
    if (grepl("2-2-C-G", req$body$data$query, fixed = TRUE)) {
      return(mock_json('{"errors":[{"message":"Cannot query field"}]}'))
    }
    answer(req)
  })

  res <- gnomad_frequencies(c("17-7676154-G-C", "2-2-C-G"), chunk_size = 1)

  expect_true(res$ok)
  out <- biohttp::body_or_null(res)
  expect_identical(nrow(out), 2L)
  expect_identical(out$rsid, c("rs1042522", NA))
  expect_identical(out$status, c("ok", "error"))
})

test_that("mitochondrial ids in a batch are no_data rows and the detail counts them", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$queries <- character()
  httr2::local_mocked_responses(gnomad_variant_mock(seen))

  ids <- c("M-3243-A-G", "17-7676154-G-C", "chrM-3243-A-G", "MT-8528-T-C")
  res <- gnomad_frequencies(ids)

  expect_true(res$ok)
  expect_match(res$detail, "mitochondrial variant ids not looked up: 3")
  expect_match(res$detail, "separate table", fixed = TRUE)
  # Only the nuclear variant went out.
  expect_length(seen$queries, 1)
  expect_false(grepl("3243", seen$queries, fixed = TRUE))
  expect_false(grepl("8528", seen$queries, fixed = TRUE))
  out <- biohttp::body_or_null(res)
  expect_identical(out$variant_id, ids)
  expect_identical(out$rsid, c(NA, "rs1042522", NA, NA))
  expect_identical(out$status, c("no_data", "ok", "no_data", "no_data"))
})

test_that("a batch of only mitochondrial ids is no_data with the reason", {
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json('{"data":{}}')
  })

  res <- gnomad_frequencies(c("M-3243-A-G", "MT-8528-T-C"))

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "mitochondrial variant ids not looked up: 2")
  expect_false(called)
})

test_that("a batch with no mitochondrial id has no detail", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$queries <- character()
  httr2::local_mocked_responses(gnomad_variant_mock(seen))

  res <- gnomad_frequencies(c("17-7676154-G-C", "1-1-A-T"))

  expect_true(res$ok)
  expect_null(res$detail)
})

# --- Chromosomes gnomAD reads ------------------------------------------------

test_that("the chromosome of an id is read without chr and in upper case", {
  expect_identical(
    gnomad_id_chromosome(c(
      "17-7676154-G-C",
      "chr17-7676154-G-C",
      "CHRx-1-A-T",
      "y:1:A:T",
      "017-1-A-T",
      "GL000220.1-1-A-T",
      "17 7676154 G-C",
      "chr17 7676154:G:C",
      "17/7676154-G-C",
      "17_7676154_G-C",
      "17.7676154.G.C",
      "17\t7676154\tG\tC",
      "17|7676154|G|C",
      "mt 3243 A G",
      "rs1042522",
      "-1-A-T"
    )),
    c(
      "17",
      "17",
      "X",
      "Y",
      "017",
      "GL000220",
      "17",
      "17",
      "17",
      "17",
      "17",
      "17",
      "17",
      "MT",
      "RS1042522",
      ""
    )
  )
})

test_that("an id on a chromosome other than 1 to 22, X or Y is never sent", {
  # gnomAD answers "Invalid variant ID" for chromosomes 99, 23, 0, XY and W,
  # and "Variant not found" for 017, which is no chromosome either. Sent in a
  # batch, the first kind turns every absent variant of its request into an
  # error row.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$queries <- character()
  httr2::local_mocked_responses(gnomad_variant_mock(seen))

  ids <- c(
    "17-7676154-G-C",
    "1-1-A-T",
    "99-100-A-T",
    "23-100-A-T",
    "0-100-A-T",
    "XY-100-A-T",
    "W-100-A-T",
    "017-7676154-G-C",
    "chrx-5-A-T",
    "Y-6-A-T",
    "22-7-A-T"
  )
  res <- gnomad_frequencies(ids)

  expect_true(res$ok)
  expect_length(seen$queries, 1)
  sent <- regmatches(
    seen$queries,
    gregexpr('variantId: "[^"]+"', seen$queries)
  )[[1]]
  expect_identical(
    sub('variantId: "([^"]+)"', "\\1", sent),
    c("17-7676154-G-C", "1-1-A-T", "chrx-5-A-T", "Y-6-A-T", "22-7-A-T")
  )
  out <- biohttp::body_or_null(res)
  expect_identical(out$variant_id, ids)
  expect_identical(
    out$status,
    c("ok", "ok", rep("no_data", 6), "ok", "ok", "ok")
  )
  # The absent variant 1-1-A-T keeps its answer: no error row, no detail.
  expect_null(res$detail)
})

test_that("a batch with no id on a chromosome gnomAD reads is no_data", {
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json('{"data":{}}')
  })

  res <- gnomad_frequencies(c("99-100-A-T", "GL000220-1-A-T"))

  expect_identical(res$status, "no_data")
  expect_false(called)
})

test_that("gnomad_frequency_by_id does not send an id on another chromosome", {
  reset_transport()
  sent <- character()
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_variant_present.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    sent <<- c(sent, req$body$data$variables$id)
    mock_json(paste(fixture, collapse = ""))
  })

  refused <- c(
    "99-100-A-T",
    "chr23-100-A-T",
    "GL000220.1:100:A:T",
    "017-7676154-G-C",
    "99 100 A T",
    "23/100/A/T",
    "W_100_A_T"
  )
  for (id in refused) {
    res <- gnomad_frequency_by_id(id)
    expect_identical(res$status, "no_data")
    expect_match(res$detail, id, fixed = TRUE)
    expect_match(res$detail, "chromosomes 1 to 22, X and Y", fixed = TRUE)
  }
  expect_identical(sent, character())
})

test_that("gnomad_frequency_by_id sends every separator form gnomAD takes", {
  # gnomAD reads a dash, a colon, a space, a tab, a slash, an underscore, a
  # dot and a pipe between the four parts of an id, mixed or not.
  reset_transport()
  sent <- character()
  fixture <- readLines(
    testthat::test_path("fixtures", "gnomad_variant_present.json"),
    warn = FALSE
  )
  httr2::local_mocked_responses(function(req) {
    sent <<- c(sent, req$body$data$variables$id)
    mock_json(paste(fixture, collapse = ""))
  })

  forms <- c(
    "17-7676154-G-C",
    "chr17-7676154-G-C",
    "17:7676154:G:C",
    "17 7676154 G-C",
    "17 7676154-G-C",
    "chr17 7676154:G:C",
    "X 154536002-C-T",
    "x-154030912-G-A",
    "17/7676154-G-C",
    "17_7676154_G-C",
    "17.7676154.G.C",
    "17\t7676154\tG\tC",
    "17|7676154|G|C"
  )
  for (id in forms) {
    reset_transport()
    expect_true(gnomad_frequency_by_id(id)$ok)
  }
  expect_identical(sent, forms)
})

test_that("every separator form of a mitochondrial id gets the mitochondrial note", {
  reset_transport()
  called <- FALSE
  httr2::local_mocked_responses(function(req) {
    called <<- TRUE
    mock_json(
      '{"errors":[{"message":"Variant not found"}],"data":{"variant":null}}'
    )
  })

  forms <- c(
    "M:3243:A:G",
    "MT 3243 A G",
    "chrM/3243/A/G",
    "m_3243_a_g",
    "chrMT.3243.A.G"
  )
  for (id in forms) {
    res <- gnomad_frequency_by_id(id)
    expect_identical(res$status, "no_data")
    expect_match(res$detail, "mitochondrial variant", fixed = TRUE)
    expect_false(grepl("chromosomes 1 to 22", res$detail, fixed = TRUE))
  }
  expect_false(called)
})

test_that("every separator form of a mitochondrial id is counted in the batch note", {
  # The batch sends the dash shape only, so the other forms were never sent.
  # They are mitochondrial ids all the same, and the note counts them.
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  seen$queries <- character()
  httr2::local_mocked_responses(gnomad_variant_mock(seen))

  ids <- c(
    "M-3243-A-G",
    "MT 3243 A G",
    "chrM:3243:A:G",
    "17-7676154-G-C",
    "17 7676154 G C"
  )
  res <- gnomad_frequencies(ids)

  expect_true(res$ok)
  expect_match(res$detail, "mitochondrial variant ids not looked up: 3")
  expect_length(seen$queries, 1)
  expect_false(grepl("3243", seen$queries, fixed = TRUE))
  out <- biohttp::body_or_null(res)
  expect_identical(out$variant_id, ids)
  # A form other than the dash shape is still not sent by the batch.
  expect_identical(
    out$status,
    c("no_data", "no_data", "no_data", "ok", "no_data")
  )

  # With nothing else to send, the envelope carries the same note.
  reset_transport()
  res <- gnomad_frequencies(c("M-3243-A-G", "MT 3243 A G"))
  expect_identical(res$status, "no_data")
  expect_match(res$detail, "mitochondrial variant ids not looked up: 2")
})

test_that("when every request is rate limited the envelope says so", {
  # The envelope of the first failed request comes back as it is, so its
  # status is not always "error".
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 429)
  })

  # One try each, so the test does not sit through the waits between tries.
  constraints <- gnomad_constraints(c("BRAF", "TP53"), max_tries = 1)
  reset_transport()
  frequencies <- gnomad_frequencies(c("1-1-A-T", "2-2-C-G"), max_tries = 1)

  for (res in list(constraints, frequencies)) {
    expect_false(res$ok)
    expect_identical(res$status, "rate_limited")
    expect_identical(res$source, "gnomAD")
  }
  reset_transport()
})
