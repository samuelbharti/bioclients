# --- Helpers -----------------------------------------------------------------

# omnipath_interactions.json holds 19 of the records OmniPath sends for NF1,
# CDKN2A, C9orf72 and GRM1 with fields=sources,references,evidences, each as
# the server sent it.

# Serve the stored interactions and resources responses by path, the way the
# client asks for them. `interactions` replaces the interactions body.
omnipath_mock <- function(interactions = NULL, resources = NULL) {
  read_raw <- function(name) {
    paste(
      readLines(testthat::test_path("fixtures", name), warn = FALSE),
      collapse = "\n"
    )
  }
  interactions <- interactions %||% read_raw("omnipath_interactions.json")
  resources <- resources %||% read_raw("omnipath_resources.json")
  function(req) {
    if (grepl("/resources", req$url, fixed = TRUE)) {
      return(mock_json(resources))
    }
    mock_json(interactions)
  }
}

omnipath_allowed <- function(license) {
  omnipath_parse_resources(
    read_fixture("omnipath_resources.json"),
    license
  )$resource
}

# One evidence entry in the shape OmniPath sends.
omnipath_entry <- function(resource, via = NULL, references = list()) {
  list(
    via = via,
    dataset = "omnipath",
    resource = resource,
    references = references
  )
}

omnipath_evidences <- function(
  directed = list(),
  undirected = list(),
  positive = list(),
  negative = list()
) {
  list(
    directed = directed,
    undirected = undirected,
    positive = positive,
    negative = negative
  )
}

# One record in the shape OmniPath sends, for the small inline bodies. By
# default SIGNOR gives the edge its direction and a positive sign.
omnipath_record <- function(
  source = "P04637",
  target = "Q00987",
  sources = list("SIGNOR"),
  references = "SIGNOR:1",
  evidences = omnipath_evidences(
    positive = list(omnipath_entry("SIGNOR", references = list("1")))
  )
) {
  list(
    source = source,
    target = target,
    source_genesymbol = "TP53",
    target_genesymbol = "MDM2",
    is_directed = TRUE,
    is_stimulation = TRUE,
    is_inhibition = FALSE,
    consensus_direction = TRUE,
    consensus_stimulation = TRUE,
    consensus_inhibition = FALSE,
    sources = sources,
    references = references,
    evidences = evidences
  )
}

# The same record as JSON, for the client tests.
omnipath_record_json <- function(...) {
  as.character(jsonlite::toJSON(
    list(omnipath_record(...)),
    auto_unbox = TRUE,
    null = "null"
  ))
}

# --- The parser on the stored response ---------------------------------------

test_that("the interactions fixture parses into one row per edge", {
  out <- omnipath_parse_interactions(read_fixture("omnipath_interactions.json"))

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 19L)
  expect_named(
    out,
    c(
      "source_uniprot",
      "target_uniprot",
      "source_symbol",
      "target_symbol",
      "is_directed",
      "is_stimulation",
      "is_inhibition",
      "consensus_direction",
      "consensus_stimulation",
      "consensus_inhibition",
      "resources",
      "n_resources",
      "pmids",
      "n_references"
    )
  )
  expect_true(all(out$is_directed))

  edge <- out[out$source_symbol == "NF1" & out$target_symbol == "HRAS", ]
  expect_identical(nrow(edge), 1L)
  expect_identical(edge$source_uniprot, "P21359")
  expect_identical(edge$target_uniprot, "P01112")
  # Both signs are reported, and the consensus picks inhibition.
  expect_true(edge$is_stimulation)
  expect_true(edge$is_inhibition)
  expect_false(edge$consensus_stimulation)
  expect_true(edge$consensus_inhibition)
  expect_identical(
    edge$resources,
    "HINT;HPRD;InnateDB;IntAct;SIGNOR;SPIKE;SPIKE_LC;Wang"
  )
  expect_identical(edge$n_resources, 8L)
  expect_identical(
    edge$pmids,
    "8628317;24431436;26635368;30655611;19718661;19777070"
  )
  expect_identical(edge$n_references, 6L)
})

# --- Trap: one symbol can be two proteins ------------------------------------

test_that("an edge is keyed on accessions, so CDKN2A gives two rows to MDM2", {
  # CDKN2A maps to P42771 and Q8N726, and each has its own edge to MDM2. A
  # parser that keyed edges on symbols would keep one and lose the other.
  out <- omnipath_parse_interactions(read_fixture("omnipath_interactions.json"))
  rows <- out[out$source_symbol == "CDKN2A" & out$target_symbol == "MDM2", ]

  expect_setequal(rows$source_uniprot, c("P42771", "Q8N726"))
})

test_that("the same accession pair twice is kept once", {
  # An edge between genes in two chunks comes back in both answers.
  body <- read_fixture("omnipath_interactions.json")
  out <- omnipath_parse_interactions(c(body, body))
  expect_identical(nrow(out), 19L)
})

# --- Trap: an end can be a complex -------------------------------------------

test_that("a complex end keeps its COMPLEX id and joined symbols", {
  out <- omnipath_parse_interactions(read_fixture("omnipath_interactions.json"))
  row <- out[out$source_uniprot == "COMPLEX:O94925_Q9P2U8", ]

  expect_identical(nrow(row), 1L)
  expect_identical(row$source_symbol, "GLS_SLC17A6")
  expect_identical(row$target_symbol, "GRM1")
})

# --- Trap: sources is an array, references one string ------------------------

test_that("references are split into unique PubMed ids", {
  body <- list(omnipath_record(
    sources = list("SIGNOR", "SPIKE"),
    references = "SIGNOR:111;SPIKE:111;SPIKE:222"
  ))
  out <- omnipath_parse_interactions(body)

  expect_identical(out$resources, "SIGNOR;SPIKE")
  expect_identical(out$pmids, "111;222")
  expect_identical(out$n_references, 2L)
})

test_that("an empty references string is NA and zero, not one blank id", {
  # OmniPath sends "" for a record with no reference, not null.
  out <- omnipath_parse_interactions(list(omnipath_record(references = "")))

  expect_true(is.na(out$pmids))
  expect_identical(out$n_references, 0L)
})

test_that("a flag the record does not carry is NA, not FALSE", {
  rec <- omnipath_record()
  rec$consensus_inhibition <- NULL
  out <- omnipath_parse_interactions(list(rec))

  expect_true(is.na(out$consensus_inhibition))
  expect_true(out$is_stimulation)
})

# --- Empty answers -----------------------------------------------------------

test_that("an empty answer is a zero-row table with every column", {
  full <- omnipath_parse_interactions(read_fixture(
    "omnipath_interactions.json"
  ))
  for (body in list(read_fixture("omnipath_empty.json"), list(), NULL)) {
    out <- omnipath_parse_interactions(body)
    expect_s3_class(out, "tbl_df")
    expect_identical(nrow(out), 0L)
    expect_identical(names(out), names(full))
  }
})

test_that("a record with no source or target is dropped", {
  body <- list(
    omnipath_record(source = ""),
    omnipath_record(target = NULL),
    omnipath_record()
  )
  expect_identical(nrow(omnipath_parse_interactions(body)), 1L)
})

# --- Trap: an error comes back with HTTP 200 ---------------------------------

test_that("the error body is recognised, and it holds no edges", {
  # A parameter value the server does not know gets HTTP 200 and an array of
  # an array of one message, not an error status.
  body <- read_fixture("omnipath_error.json")

  expect_match(omnipath_error_message(body), "Unknown values for argument")
  expect_identical(nrow(omnipath_parse_interactions(body)), 0L)
  expect_null(omnipath_error_message(read_fixture(
    "omnipath_interactions.json"
  )))
  expect_null(omnipath_error_message(read_fixture("omnipath_empty.json")))
})

# --- The licence table -------------------------------------------------------

test_that("the commercial level keeps only resources that allow commercial use", {
  out <- omnipath_parse_resources(
    read_fixture("omnipath_resources.json"),
    "commercial"
  )

  expect_s3_class(out, "tbl_df")
  expect_named(out, c("resource", "license", "purpose", "license_url"))
  expect_true(all(c("SIGNOR", "IntAct", "BioGRID") %in% out$resource))
  expect_false(any(
    c("Wang", "HPRD", "HINT", "PhosphoSite", "TRIP") %in% out$resource
  ))
  expect_identical(out$license[out$resource == "SIGNOR"], "CC BY 4.0")
})

test_that("the academic level keeps both spellings of non-profit", {
  # /resources writes the purpose as non_profit for some resources and as
  # nonprofit for others.
  body <- read_fixture("omnipath_resources.json")
  academic <- omnipath_parse_resources(body, "academic")$resource
  commercial <- omnipath_parse_resources(body, "commercial")$resource

  expect_true(all(c("PhosphoNetworks", "Kirouac2010", "Wang") %in% academic))
  expect_false(any(c("PhosphoNetworks", "Kirouac2010") %in% commercial))
  expect_true(all(commercial %in% academic))
})

test_that("a composite counts through its components, never through itself", {
  # CollecTRI2 names itself among its components. It has no licence of its
  # own, so counting itself would let it in on nothing.
  body <- read_fixture("omnipath_resources.json")
  expect_true(
    "CollecTRI2" %in% omnipath_parse_resources(body, "commercial")$resource
  )

  composite <- list(license = list(name = "Composite", purpose = "composite"))
  inline <- list(
    Alone = c(composite, list(components = list("Alone"))),
    NcOnly = c(composite, list(components = list("NcOnly", "Nc"))),
    Nc = list(license = list(name = "CC BY-NC 4.0", purpose = "academic"))
  )
  expect_identical(nrow(omnipath_parse_resources(inline, "commercial")), 0L)
  expect_setequal(
    omnipath_parse_resources(inline, "academic")$resource,
    c("NcOnly", "Nc")
  )
})

test_that("a resource with no licence purpose is never kept", {
  body <- list(
    Unknown = list(license = list(name = "Unknown")),
    Bare = list(),
    SIGNOR = list(license = list(name = "CC BY 4.0", purpose = "commercial"))
  )
  expect_identical(
    omnipath_parse_resources(body, "academic")$resource,
    "SIGNOR"
  )
})

test_that("a resources body that is not an object gives zero rows", {
  expect_identical(nrow(omnipath_parse_resources(list())), 0L)
  expect_identical(nrow(omnipath_parse_resources(NULL)), 0L)
  expect_identical(nrow(omnipath_parse_resources(list(1, 2))), 0L)
})

# --- Trap: the server does not apply the licence value -----------------------

test_that("the commercial filter removes resources, their PubMed ids and empty edges", {
  # The server answers license=commercial with the same records as academic,
  # Wang, HPRD and the other non-commercial resources included.
  body <- read_fixture("omnipath_interactions.json")
  out <- omnipath_parse_interactions(body, omnipath_allowed("commercial"))

  all_resources <- unlist(strsplit(out$resources, ";", fixed = TRUE))
  expect_false(any(
    c("Wang", "HPRD", "HINT", "TRIP", "Cellinker", "KEA") %in% all_resources
  ))

  # GRM1 to TRPC1 rests on TRIP alone, which is CC BY-NC-SA 3.0.
  expect_false(any(out$source_symbol == "GRM1" & out$target_symbol == "TRPC1"))
  expect_identical(nrow(out), 17L)

  # 30655611 is cited by HINT alone, so it goes with HINT.
  edge <- out[out$source_symbol == "NF1" & out$target_symbol == "HRAS", ]
  expect_identical(edge$resources, "InnateDB;IntAct;SIGNOR;SPIKE;SPIKE_LC")
  expect_identical(edge$pmids, "8628317;24431436;19718661;26635368;19777070")
  expect_identical(edge$n_references, 5L)
  # SPIKE gives the stimulation and SIGNOR the inhibition, so both stay.
  expect_true(edge$is_stimulation)
  expect_true(edge$is_inhibition)
})

test_that("an edge only a removed resource directs is dropped", {
  # ADORA1 to GRM1: Cellinker (academic use only) gives the direction, while
  # SPIKE_LC and HPRD list the pair as undirected. SPIKE_LC allows commercial
  # use, but on this edge it gives no direction.
  body <- read_fixture("omnipath_interactions.json")
  full <- omnipath_parse_interactions(body)
  out <- omnipath_parse_interactions(body, omnipath_allowed("commercial"))
  pair <- function(x) x$source_symbol == "ADORA1" & x$target_symbol == "GRM1"

  expect_true(full$is_directed[pair(full)])
  expect_false(any(pair(out)))
})

test_that("a sign only a removed resource gives is dropped, and so is the consensus", {
  # E2F1 to CDKN2A is inhibition for Wang alone, which is CC BY-NC 3.0.
  body <- read_fixture("omnipath_interactions.json")
  full <- omnipath_parse_interactions(body)
  out <- omnipath_parse_interactions(body, omnipath_allowed("commercial"))
  pick <- function(x) {
    x[x$source_uniprot == "Q01094" & x$target_uniprot == "P42771", ]
  }

  expect_true(pick(full)$is_inhibition)
  expect_true(pick(full)$consensus_direction)
  edge <- pick(out)
  expect_true(edge$is_directed)
  expect_true(edge$is_stimulation)
  expect_false(edge$is_inhibition)
  expect_true(is.na(edge$consensus_direction))
  expect_true(is.na(edge$consensus_stimulation))
  expect_true(is.na(edge$consensus_inhibition))
})

test_that("an edge the filter takes nothing from keeps OmniPath's columns", {
  # CDKN2A to BCL2L1 rests on SPIKE and SPIKE_LC, both CC BY 4.0.
  body <- read_fixture("omnipath_interactions.json")
  full <- omnipath_parse_interactions(body)
  out <- omnipath_parse_interactions(body, omnipath_allowed("commercial"))
  pick <- function(x) x[x$target_symbol == "BCL2L1", ]

  expect_identical(nrow(pick(out)), 2L)
  expect_identical(pick(out), pick(full))
})

test_that("the academic filter keeps every edge, and clears the consensus after KEGG", {
  # KEGG has no entry in /resources, so its evidence is removed at every
  # level, and the consensus of the six edges it touches cannot be kept.
  body <- read_fixture("omnipath_interactions.json")
  full <- omnipath_parse_interactions(body)
  out <- omnipath_parse_interactions(body, omnipath_allowed("academic"))
  consensus <- c(
    "consensus_direction",
    "consensus_stimulation",
    "consensus_inhibition"
  )

  expect_identical(
    out[, setdiff(names(out), consensus)],
    full[, setdiff(names(full), consensus)]
  )
  kegg <- vapply(
    body,
    function(rec) {
      kinds <- c("directed", "undirected", "positive", "negative")
      entries <- unlist(rec$evidences[kinds], recursive = FALSE)
      "KEGG" %in% vapply(entries, function(e) e$resource, character(1))
    },
    logical(1)
  )
  expect_identical(sum(kegg), 6L)
  expect_true(all(is.na(as.matrix(out[kegg, consensus]))))
  expect_identical(out[!kegg, ], full[!kegg, ])
})

test_that("an undirected listing by an allowed resource does not keep an edge", {
  # PPP3CB to JUN: DEPOD (CC BY-NC 4.0) gives the direction, and Lit-BM-17
  # (CC BY 4.0) lists the pair as undirected.
  rec <- omnipath_record(
    source = "P16298",
    target = "P05412",
    sources = list("DEPOD", "Lit-BM-17"),
    references = "DEPOD:17215518;Lit-BM-17:17952113",
    evidences = omnipath_evidences(
      directed = list(omnipath_entry("DEPOD", references = list("17215518"))),
      undirected = list(
        omnipath_entry("Lit-BM-17", references = list("17952113"))
      )
    )
  )
  rec$is_stimulation <- FALSE

  expect_identical(
    nrow(omnipath_parse_interactions(list(rec), allowed = "Lit-BM-17")),
    0L
  )
  expect_identical(
    omnipath_parse_interactions(list(rec), allowed = c("DEPOD", "Lit-BM-17")),
    omnipath_parse_interactions(list(rec))
  )
})

test_that("a removed sign is recomputed, and the consensus is NA", {
  rec <- omnipath_record(
    sources = list("SIGNOR", "Wang"),
    references = "SIGNOR:1;Wang:2",
    evidences = omnipath_evidences(
      positive = list(omnipath_entry("SIGNOR", references = list("1"))),
      negative = list(omnipath_entry("Wang", references = list("2")))
    )
  )
  rec$is_inhibition <- TRUE

  out <- omnipath_parse_interactions(list(rec), allowed = "SIGNOR")

  expect_true(out$is_directed)
  expect_true(out$is_stimulation)
  expect_false(out$is_inhibition)
  expect_true(is.na(out$consensus_direction))
  expect_identical(out$resources, "SIGNOR")
  expect_identical(out$pmids, "1")
})

test_that("a composite stays on an edge only through an allowed member there", {
  # CollecTRI2 has an entry of its own next to the entries of the resources
  # it gathers, which name it in `via`. It is in the allowed list because
  # SIGNOR_CollecTRI2 is, but on an edge where only TRRUST_CollecTRI2 backs
  # it, its entry holds TRRUST data.
  record <- function(target, member) {
    omnipath_record(
      target = target,
      sources = list("CollecTRI2", "SIGNOR", paste0(member, "_CollecTRI2")),
      references = "CollecTRI2:5;SIGNOR:1",
      evidences = omnipath_evidences(
        positive = list(
          omnipath_entry("SIGNOR", references = list("1")),
          omnipath_entry(member, via = "CollecTRI2"),
          omnipath_entry("CollecTRI2", references = list("5"))
        )
      )
    )
  }
  allowed <- c("SIGNOR", "SIGNOR_CollecTRI2", "CollecTRI2")

  out <- omnipath_parse_interactions(
    list(record("Q00987", "SIGNOR"), record("P01112", "TRRUST")),
    allowed
  )

  expect_identical(
    out$resources,
    c("CollecTRI2;SIGNOR;SIGNOR_CollecTRI2", "SIGNOR")
  )
  expect_identical(out$pmids, c("5;1", "1"))
  expect_identical(is.na(out$consensus_direction), c(FALSE, TRUE))
})

test_that("with a filter, a record with no evidence stays only when nothing is removed", {
  rec <- omnipath_record(sources = list("SIGNOR", "Wang"), evidences = NULL)

  expect_identical(
    nrow(omnipath_parse_interactions(list(rec), allowed = "SIGNOR")),
    0L
  )
  expect_identical(
    omnipath_parse_interactions(list(rec), allowed = c("SIGNOR", "Wang")),
    omnipath_parse_interactions(list(rec))
  )
})

test_that("with a filter, a PubMed id with no resource prefix is dropped", {
  body <- list(omnipath_record(references = "SIGNOR:1;2"))
  expect_identical(omnipath_parse_interactions(body)$pmids, "1;2")
  expect_identical(
    omnipath_parse_interactions(body, allowed = "SIGNOR")$pmids,
    "1"
  )
})

# --- Identifiers -------------------------------------------------------------

test_that("identifiers are upper-cased, except the orf of a symbol", {
  # OmniPath matches with case: nf1 and C9ORF72 find nothing.
  expect_identical(
    omnipath_ids(c("nf1", " p21359 ", "c9orf72", "CXorf38", "C1ORF112")),
    c("NF1", "P21359", "C9orf72", "CXorf38", "C1orf112")
  )
})

test_that("an isoform or version is dropped from an accession only", {
  # P21359-1 finds nothing. NKX2-1 is a gene symbol and keeps its hyphen.
  expect_identical(
    omnipath_ids(c("P21359-1", "P15056.3", "A0A024RBG1-2", "NKX2-1", "HLA-A")),
    c("P21359", "P15056", "A0A024RBG1", "NKX2-1", "HLA-A")
  )
})

test_that("blanks and repeats are dropped", {
  expect_identical(
    omnipath_ids(c("NF1", "", NA, "nf1", "TP53")),
    c("NF1", "TP53")
  )
  expect_identical(omnipath_ids(NULL), character())
})

test_that("a string with several genes is split on any separator", {
  # Cleaning first would delete the separators and glue the genes together
  # into TP53MDM2.
  expect_identical(
    omnipath_ids(c("TP53, MDM2", "nf1 kras", "HRAS,\tP21359")),
    c("TP53", "MDM2", "NF1", "KRAS", "HRAS", "P21359")
  )
  expect_identical(
    omnipath_ids(c("CDK1;MYC", "BRAF/RAF1", "EGFR|ERBB2", "HLA-A")),
    c("CDK1", "MYC", "BRAF", "RAF1", "EGFR", "ERBB2", "HLA-A")
  )
  expect_identical(omnipath_ids(" , "), character())
})

# --- The client half ---------------------------------------------------------

test_that("the request asks for directed human edges with their evidence", {
  # directed=no would send only the undirected edges, so directed=yes is sent
  # even though it is the server default.
  reset_transport()
  urls <- character()
  mock <- omnipath_mock()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock(req)
  })

  omnipath_interactions(c("nf1", "c9orf72", "P21359-1"))

  edges_url <- urls[grepl("/interactions", urls, fixed = TRUE)]
  expect_length(edges_url, 1L)
  expect_match(edges_url, "partners=NF1%2CC9orf72%2CP21359", fixed = TRUE)
  expect_match(edges_url, "directed=yes", fixed = TRUE)
  expect_match(edges_url, "genesymbols=yes", fixed = TRUE)
  expect_match(
    edges_url,
    "fields=sources%2Creferences%2Cevidences",
    fixed = TRUE
  )
  expect_match(edges_url, "datasets=omnipath", fixed = TRUE)
  expect_match(edges_url, "organisms=9606", fixed = TRUE)
  expect_match(edges_url, "format=json", fixed = TRUE)
  expect_match(edges_url, "license=commercial", fixed = TRUE)
  expect_true(any(grepl("/resources", urls, fixed = TRUE)))
})

test_that("the default licence is commercial, and the filter runs here", {
  reset_transport()
  httr2::local_mocked_responses(omnipath_mock())

  res <- omnipath_interactions(c("NF1", "CDKN2A", "C9orf72", "GRM1"))
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_identical(nrow(out), 17L)
  expect_false(any(grepl("Wang", out$resources, fixed = TRUE)))
  expect_false(any(out$source_symbol == "ADORA1"))
})

test_that("a string of several genes is sent as several partners", {
  reset_transport()
  url <- NULL
  mock <- omnipath_mock()
  httr2::local_mocked_responses(function(req) {
    if (grepl("/interactions", req$url, fixed = TRUE)) {
      url <<- req$url
    }
    mock(req)
  })

  omnipath_interactions("TP53, MDM2")

  expect_match(url, "partners=TP53%2CMDM2&", fixed = TRUE)
})

test_that("license = academic is sent and keeps the non-commercial resources", {
  reset_transport()
  url <- NULL
  mock <- omnipath_mock()
  httr2::local_mocked_responses(function(req) {
    if (grepl("/interactions", req$url, fixed = TRUE)) {
      url <<- req$url
    }
    mock(req)
  })

  out <- biohttp::body_or_null(
    omnipath_interactions("NF1", license = "academic")
  )

  expect_match(url, "license=academic", fixed = TRUE)
  expect_identical(nrow(out), 19L)
  expect_true(any(grepl("Wang", out$resources, fixed = TRUE)))
})

test_that("edges backed only by non-commercial resources are no_data", {
  reset_transport()
  body <- omnipath_record_json(
    source = "Q13255",
    target = "P48995",
    sources = list("TRIP"),
    references = "TRIP:14614461",
    evidences = omnipath_evidences(
      positive = list(omnipath_entry("TRIP", references = list("14614461")))
    )
  )
  httr2::local_mocked_responses(omnipath_mock(interactions = body))

  res <- omnipath_interactions("GRM1")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "commercial use")
})

test_that("within keeps only the edges between the genes asked about", {
  reset_transport()
  httr2::local_mocked_responses(omnipath_mock())

  res <- omnipath_interactions(
    c("NF1", "CDKN2A", "C9orf72", "GRM1", "MDM2", "P01112"),
    within = TRUE
  )
  out <- biohttp::body_or_null(res)

  # HRAS is matched by its accession, MDM2 by its symbol.
  expect_identical(nrow(out), 3L)
  expect_setequal(out$source_uniprot, c("P21359", "P42771", "Q8N726"))
  expect_false(any(grepl(
    "^COMPLEX:",
    c(out$source_uniprot, out$target_uniprot)
  )))
})

test_that("within with one gene is no_data and never reaches the network", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("[]")
  })

  expect_identical(
    omnipath_interactions("TP53", within = TRUE)$status,
    "no_data"
  )
  expect_identical(calls, 0L)
})

test_that("an unknown gene is no_data, and the licence table is not fetched", {
  # OmniPath answers [] for an identifier it does not know.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_json("[]")
  })

  res <- omnipath_interactions("NOTAGENE123")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "NOTAGENE123", fixed = TRUE)
  expect_length(urls, 1L)
})

test_that("an error sent with HTTP 200 is an error envelope", {
  reset_transport()
  error_body <- paste(
    readLines(
      testthat::test_path("fixtures", "omnipath_error.json"),
      warn = FALSE
    ),
    collapse = "\n"
  )
  httr2::local_mocked_responses(omnipath_mock(interactions = error_body))

  res <- omnipath_interactions("NF1")

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$source, "OmniPath")
  expect_match(res$detail, "Unknown values for argument")
})

test_that("a failed request passes the envelope straight through", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 503)
  })

  res <- omnipath_interactions("NF1")

  expect_false(res$ok)
  expect_identical(res$source, "OmniPath")
  reset_transport()
})

test_that("a failed licence table fails the call", {
  # Without it the filter cannot run, and the edges would go out unchecked.
  reset_transport()
  mock <- omnipath_mock()
  httr2::local_mocked_responses(function(req) {
    if (grepl("/resources", req$url, fixed = TRUE)) {
      return(httr2::response(status_code = 503))
    }
    mock(req)
  })

  res <- omnipath_interactions("NF1")

  expect_false(res$ok)
  expect_false(identical(res$status, "no_data"))
  reset_transport()
})

test_that("a licence table that is not an object is an error, not no_data", {
  # Every edge would be dropped, and a set with edges would read as having
  # none.
  reset_transport()
  httr2::local_mocked_responses(omnipath_mock(resources = "[]"))

  res <- omnipath_interactions("NF1")

  expect_identical(res$status, "error")
  expect_match(res$error, "licence table")
})

test_that("a licence table no level can read is an error, not no_data", {
  # A licence sent as a string, or a purpose spelled in a new way, leaves no
  # resource allowed, so every edge would be dropped.
  as_string <- '{"SIGNOR": {"license": "CC BY 4.0"},
    "SPIKE": {"license": "CC BY 4.0"}}'
  new_spelling <- '{"SIGNOR": {"license": {"name": "CC BY 4.0",
    "purpose": "Commercial use"}}}'
  for (resources in c(as_string, new_spelling)) {
    reset_transport()
    httr2::local_mocked_responses(omnipath_mock(resources = resources))

    res <- omnipath_interactions("NF1")

    expect_identical(res$status, "error")
    expect_match(res$detail, "licence table could not be read", fixed = TRUE)
  }
})

test_that("edges sent without their evidence are an error, not a short table", {
  # The licence filter reads the evidence of each edge. Without it, every
  # edge with a removed resource would go.
  reset_transport()
  body <- omnipath_record_json(evidences = NULL)
  httr2::local_mocked_responses(omnipath_mock(interactions = body))

  res <- omnipath_interactions("TP53")

  expect_identical(res$status, "error")
  expect_match(res$detail, "evidence", fixed = TRUE)
})

# --- Trap: a long list is split ----------------------------------------------

test_that("a long list goes out in chunks, and a shared edge is kept once", {
  # The server answers 414 for a request line over about 8 KB.
  reset_transport()
  partners <- character()
  mock <- omnipath_mock(interactions = omnipath_record_json())
  httr2::local_mocked_responses(function(req) {
    if (grepl("/interactions", req$url, fixed = TRUE)) {
      sent <- sub(".*[?&]partners=([^&]*).*", "\\1", req$url)
      partners <<- c(partners, utils::URLdecode(sent))
    }
    mock(req)
  })
  genes <- paste0("GENE", seq_len(2L * OMNIPATH_CHUNK + 50L))

  res <- omnipath_interactions(genes)

  expect_length(partners, 3L)
  sizes <- lengths(strsplit(partners, ",", fixed = TRUE))
  expect_true(all(sizes <= OMNIPATH_CHUNK))
  expect_identical(sum(sizes), length(genes))
  # Every chunk sent the same edge back.
  expect_identical(nrow(biohttp::body_or_null(res)), 1L)
})

# Serve the fixture for every chunk but `failing`, which gets `status`.
omnipath_chunk_mock <- function(failing, status) {
  calls <- 0L
  mock <- omnipath_mock()
  function(req) {
    if (grepl("/interactions", req$url, fixed = TRUE)) {
      calls <<- calls + 1L
      if (calls == failing) {
        return(httr2::response(status_code = status))
      }
    }
    mock(req)
  }
}

test_that("a 404 on a later chunk is an error, not no_data", {
  # biohttp calls a 404 no_data. The first chunk had edges, so the call has
  # to fail.
  reset_transport()
  httr2::local_mocked_responses(omnipath_chunk_mock(2L, 404L))

  res <- omnipath_interactions(paste0("GENE", seq_len(OMNIPATH_CHUNK + 1L)))

  expect_identical(res$status, "error")
  expect_identical(res$http, 404L)
  expect_match(res$detail, "chunk 2 of 2", fixed = TRUE)
  expect_null(res$data)
  reset_transport()
})

test_that("a 404 on the first of several chunks is an error too", {
  # The chunks after it were never asked, so no_data would speak for genes
  # the server never saw.
  reset_transport()
  httr2::local_mocked_responses(omnipath_chunk_mock(1L, 404L))

  res <- omnipath_interactions(paste0("GENE", seq_len(OMNIPATH_CHUNK + 1L)))

  expect_identical(res$status, "error")
  expect_match(res$detail, "chunk 1 of 2", fixed = TRUE)
  reset_transport()
})

test_that("a timeout on a later chunk stays a timeout", {
  reset_transport()
  httr2::local_mocked_responses(omnipath_chunk_mock(2L, 408L))

  res <- omnipath_interactions(paste0("GENE", seq_len(OMNIPATH_CHUNK + 1L)))

  expect_identical(res$status, "timeout")
  expect_null(res$data)
  reset_transport()
})

# --- Complexes ---------------------------------------------------------------

# The live answers of 2026-12-23 for GFRA1, whose accession is P56159:
#
# - omnipath_gfra1_interactions.json: /interactions?partners=GFRA1, cut to
#   3 of its 7 records.
# - omnipath_gfra1_complexes.json: /complexes?proteins=P56159, its 2
#   complexes.
# - omnipath_gfra1_complex_edges.json: /interactions with the ids of those 2
#   complexes as partners, 3 records.
#
# The mock serves each by path, and seen$urls lists the requests. `complexes`
# and `complex_edges` replace a body. `complexes_status` sets the status of
# the /complexes answer, and `complex_edges_status` that of the answer to a
# request for the edges of complexes.
omnipath_complex_mock <- function(
  seen,
  interactions = NULL,
  complexes = NULL,
  complex_edges = NULL,
  complexes_status = 200L,
  complex_edges_status = 200L
) {
  interactions <- interactions %||%
    read_fixture_text("omnipath_gfra1_interactions.json")
  complexes <- complexes %||%
    read_fixture_text("omnipath_gfra1_complexes.json")
  complex_edges <- complex_edges %||%
    read_fixture_text("omnipath_gfra1_complex_edges.json")
  resources <- read_fixture_text("omnipath_resources.json")
  function(req) {
    seen$urls <- c(seen$urls, utils::URLdecode(req$url))
    if (grepl("/resources", req$url, fixed = TRUE)) {
      return(mock_json(resources))
    }
    if (grepl("/complexes", req$url, fixed = TRUE)) {
      return(mock_json(complexes, status = complexes_status))
    }
    if (grepl("partners=COMPLEX", req$url, fixed = TRUE)) {
      return(mock_json(complex_edges, status = complex_edges_status))
    }
    mock_json(interactions)
  }
}

test_that("by default the edges of a complex that holds the gene are not read", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(omnipath_complex_mock(seen))

  out <- biohttp::body_or_null(omnipath_interactions("GFRA1"))

  expect_false(any(grepl("/complexes", seen$urls, fixed = TRUE)))
  expect_false(any(grepl(
    "^COMPLEX:",
    c(out$source_uniprot, out$target_uniprot)
  )))
})

test_that("complexes = TRUE adds the edges of the complexes that hold the gene", {
  # GFRA1 and RET form COMPLEX:P07949_P56159. ARTN and GDNF act on it, and
  # partners=GFRA1 returns neither edge.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(omnipath_complex_mock(seen))

  res <- omnipath_interactions("GFRA1", complexes = TRUE)
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_null(res$detail)
  on_complex <- out[out$target_uniprot == "COMPLEX:P07949_P56159", ]
  expect_setequal(on_complex$source_symbol, c("ARTN", "GDNF"))
  expect_identical(unique(on_complex$target_symbol), "GFRA1_RET")
  expect_true(all(on_complex$is_directed))
  # The single-protein edges are still there: RET and GDNF on GFRA1. The
  # edge to TREM2 comes from Cellinker alone, which the commercial level
  # leaves out.
  expect_true("P56159" %in% out$target_uniprot)
  expect_identical(nrow(out), 4L)

  # The symbol's accession comes from its single-protein edges, and the
  # complexes are asked for by accession.
  listed <- seen$urls[grepl("/complexes", seen$urls, fixed = TRUE)]
  expect_length(listed, 1L)
  expect_match(listed, "proteins=P56159&", fixed = TRUE)
  asked <- seen$urls[grepl("partners=COMPLEX", seen$urls, fixed = TRUE)]
  expect_length(asked, 1L)
  expect_match(
    asked,
    "partners=COMPLEX:P07949_P56159,COMPLEX:P07949_P39905_P56159&",
    fixed = TRUE
  )
  expect_match(asked, "directed=yes", fixed = TRUE)
  expect_match(asked, "datasets=omnipath", fixed = TRUE)
  expect_match(asked, "fields=sources,references,evidences", fixed = TRUE)
})

test_that("the licence filter runs on the edges of a complex too", {
  # NRTN acts on the complex in ICELLNET alone, and the stored licence table
  # has no entry for ICELLNET, so that edge is dropped at both levels.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(omnipath_complex_mock(seen))
  raw <- read_fixture("omnipath_gfra1_complex_edges.json")

  out <- biohttp::body_or_null(
    omnipath_interactions("GFRA1", complexes = TRUE, license = "academic")
  )
  on_complex <- out[out$target_uniprot == "COMPLEX:P07949_P56159", ]

  expect_true("NRTN" %in% vapply(raw, `[[`, character(1), "source_genesymbol"))
  expect_false("NRTN" %in% on_complex$source_symbol)
  expect_false(any(grepl("ICELLNET", on_complex$resources, fixed = TRUE)))
})

test_that("an accession is sent to the complex list as given", {
  # No single-protein edge is needed to find the complexes of an accession.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(omnipath_complex_mock(
    seen,
    interactions = "[]"
  ))

  res <- omnipath_interactions("P56159-1", complexes = TRUE)
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  expect_identical(nrow(out), 2L)
  expect_true(all(out$target_uniprot == "COMPLEX:P07949_P56159"))
  expect_true(any(grepl(
    "/complexes?proteins=P56159&",
    seen$urls,
    fixed = TRUE
  )))
})

test_that("a symbol with no single-protein edge has its complexes left out, and detail says so", {
  # The complex list takes accessions only, and OmniPath gives the accession
  # of a symbol only on a single-protein edge.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(omnipath_complex_mock(
    seen,
    interactions = "[]"
  ))

  res <- omnipath_interactions("POLR2K", complexes = TRUE)

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "POLR2K", fixed = TRUE)
  expect_match(res$detail, "accession", fixed = TRUE)
  expect_false(any(grepl("/complexes", seen$urls, fixed = TRUE)))

  reset_transport()
  httr2::local_mocked_responses(omnipath_complex_mock(seen))
  both <- omnipath_interactions(c("GFRA1", "POLR2K"), complexes = TRUE)
  expect_true(both$ok)
  expect_match(both$detail, "complexes were not read for POLR2K", fixed = TRUE)
  expect_false(grepl("GFRA1", both$detail, fixed = TRUE))
})

test_that("within keeps a complex when every member is in the set", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(omnipath_complex_mock(seen))

  res <- omnipath_interactions(
    c("GFRA1", "RET", "GDNF"),
    within = TRUE,
    complexes = TRUE
  )
  out <- biohttp::body_or_null(res)

  expect_true(res$ok)
  # RET on GFRA1, GDNF on GFRA1, and GDNF on the complex of GFRA1 and RET.
  # ARTN on the complex is out, because ARTN is not in the set.
  expect_identical(nrow(out), 3L)
  on_complex <- out[grepl("^COMPLEX:", out$target_uniprot), ]
  expect_identical(on_complex$source_symbol, "GDNF")
  expect_identical(on_complex$target_uniprot, "COMPLEX:P07949_P56159")
})

test_that("within leaves out a complex with a member outside the set", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(omnipath_complex_mock(seen))

  res <- omnipath_interactions(
    c("GFRA1", "GDNF"),
    within = TRUE,
    complexes = TRUE
  )
  out <- biohttp::body_or_null(res)

  expect_identical(out$source_symbol, "GDNF")
  expect_identical(out$target_symbol, "GFRA1")
  # RET is in both complexes, so neither is asked for.
  expect_false(any(grepl("partners=COMPLEX", seen$urls, fixed = TRUE)))
})

test_that("without complexes = TRUE, within never keeps a complex end", {
  edges <- omnipath_parse_interactions(
    read_fixture("omnipath_gfra1_complex_edges.json")
  )
  ids <- c("GFRA1", "RET", "GDNF")

  expect_identical(nrow(omnipath_within(edges, ids)), 0L)
  kept <- omnipath_within(edges, ids, members = c("P56159", "P07949", "P39905"))
  expect_identical(kept$source_symbol, "GDNF")
  # The members can be matched by symbol alone.
  expect_identical(
    omnipath_within(edges, ids, members = character())$source_symbol,
    "GDNF"
  )
})

test_that("a failed complex list fails the call", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    omnipath_complex_mock(seen, complexes = "{}", complexes_status = 503L)
  )
  down <- omnipath_interactions("GFRA1", complexes = TRUE, max_tries = 1)
  expect_false(down$ok)
  expect_identical(down$http, 503L)
  expect_null(down$data)

  # biohttp calls a 404 no_data, which would read as a gene with no edges.
  reset_transport()
  httr2::local_mocked_responses(
    omnipath_complex_mock(seen, complexes = "{}", complexes_status = 404L)
  )
  gone <- omnipath_interactions("GFRA1", complexes = TRUE, max_tries = 1)
  expect_identical(gone$status, "error")
  expect_match(gone$detail, "complex", fixed = TRUE)
  reset_transport()
})

test_that("an error body from the complex list is an error", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    omnipath_complex_mock(
      seen,
      complexes = read_fixture_text("omnipath_error.json")
    )
  )

  res <- omnipath_interactions("GFRA1", complexes = TRUE)

  expect_identical(res$status, "error")
  expect_null(res$data)
})

test_that("a gene in no complex gets its single-protein edges and one more request", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(omnipath_complex_mock(seen, complexes = "[]"))

  res <- omnipath_interactions("GFRA1", complexes = TRUE)

  expect_true(res$ok)
  expect_identical(nrow(biohttp::body_or_null(res)), 2L)
  expect_false(any(grepl("partners=COMPLEX", seen$urls, fixed = TRUE)))
  # The single-protein edges, the complex list and the licence table.
  expect_length(seen$urls, 3L)
  expect_identical(sum(grepl("/complexes", seen$urls, fixed = TRUE)), 1L)
})

test_that("a failed request for the edges of the complexes fails the call", {
  # The single-protein edges and the complex list came through, so a table
  # of those alone would read as complete.
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(
    omnipath_complex_mock(
      seen,
      complex_edges = "{}",
      complex_edges_status = 503L
    )
  )
  down <- omnipath_interactions("GFRA1", complexes = TRUE, max_tries = 1)
  expect_false(down$ok)
  expect_identical(down$http, 503L)
  expect_null(down$data)
  # The licence table is not asked for after the failure.
  expect_false(any(grepl("/resources", seen$urls, fixed = TRUE)))

  # biohttp calls a 404 no_data, and the gene has single-protein edges.
  reset_transport()
  httr2::local_mocked_responses(
    omnipath_complex_mock(
      seen,
      complex_edges = "{}",
      complex_edges_status = 404L
    )
  )
  gone <- omnipath_interactions("GFRA1", complexes = TRUE, max_tries = 1)
  expect_identical(gone$status, "error")
  expect_identical(gone$http, 404L)
  expect_match(gone$detail, "the complex edges, chunk 1 of 1", fixed = TRUE)
  expect_null(gone$data)

  # An error message sent with HTTP 200.
  reset_transport()
  httr2::local_mocked_responses(
    omnipath_complex_mock(
      seen,
      complex_edges = read_fixture_text("omnipath_error.json")
    )
  )
  refused <- omnipath_interactions("GFRA1", complexes = TRUE)
  expect_identical(refused$status, "error")
  expect_null(refused$data)
  reset_transport()
})

test_that("complex ids are grouped by their length as sent, whatever the list", {
  # An id is sent with its ":" as "%3A", and a "%2C" joins it to the next.
  sent_length <- function(ids) {
    sum(nchar(vapply(ids, utils::URLencode, character(1), reserved = TRUE))) +
      3L * (length(ids) - 1L)
  }
  ids <- c(
    sprintf("COMPLEX:P56159_Q%05d", 1:400),
    # A member that is a chemical has a colon of its own.
    sprintf("COMPLEX:CHEBI:%d_P07949_P39905", 16000:16200),
    paste0("COMPLEX:", paste(sprintf("P%05d", 1:60), collapse = "_")),
    "COMPLEX:O14862"
  )

  groups <- omnipath_id_groups(ids)

  expect_gt(length(groups), 2L)
  expect_identical(unlist(groups), ids)
  expect_true(all(
    vapply(groups, sent_length, numeric(1)) <= OMNIPATH_PARTNERS_MAX
  ))
  # A group is closed only when the next id does not fit.
  for (i in seq_len(length(groups) - 1L)) {
    expect_gt(
      sent_length(c(groups[[i]], groups[[i + 1L]][[1]])),
      OMNIPATH_PARTNERS_MAX
    )
  }
  expect_identical(omnipath_id_groups(ids[1]), list(ids[1]))
  expect_identical(omnipath_id_groups(ids[1:2]), list(ids[1:2]))
  expect_length(omnipath_id_groups(character()), 0L)
})

test_that("many complexes go out in requests under the request-line limit", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  seen <- new.env()
  # 600 complexes of P56159 with one other member each.
  complexes <- jsonlite::toJSON(
    lapply(seq_len(600), function(i) {
      list(
        components = list("P56159", sprintf("Q%05d", i)),
        components_genesymbols = list("GFRA1", sprintf("G%d", i))
      )
    }),
    auto_unbox = TRUE
  )
  httr2::local_mocked_responses(
    omnipath_complex_mock(seen, complexes = complexes)
  )

  res <- omnipath_interactions("GFRA1", complexes = TRUE)

  asked <- seen$urls[grepl("partners=COMPLEX", seen$urls, fixed = TRUE)]
  sent <- sub(".*[?&]partners=([^&]*).*", "\\1", asked)
  expect_gt(length(asked), 1L)
  expect_true(all(
    nchar(vapply(sent, utils::URLencode, character(1), reserved = TRUE)) <=
      OMNIPATH_PARTNERS_MAX
  ))
  expect_identical(
    sum(lengths(strsplit(sent, ",", fixed = TRUE))),
    600L
  )
  expect_true(res$ok)
})

# --- Caller errors -----------------------------------------------------------

test_that("bad arguments stop before any request", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("[]")
  })

  expect_error(omnipath_interactions("NF1", within = NA), "within")
  expect_error(omnipath_interactions("NF1", within = "yes"), "within")
  expect_error(omnipath_interactions("NF1", complexes = NA), "complexes")
  expect_error(omnipath_interactions("NF1", complexes = "yes"), "complexes")
  expect_error(omnipath_interactions("NF1", license = "ignore"))
  expect_error(omnipath_parse_resources(list(), license = "nonprofit"))
  expect_identical(calls, 0L)
})

test_that("no usable identifier never reaches the network", {
  reset_transport()
  calls <- 0L
  httr2::local_mocked_responses(function(req) {
    calls <<- calls + 1L
    mock_json("[]")
  })

  expect_identical(omnipath_interactions(NULL)$status, "no_data")
  expect_identical(omnipath_interactions(character())$status, "no_data")
  expect_identical(omnipath_interactions(c("", NA, " "))$status, "no_data")
  expect_identical(calls, 0L)
})
