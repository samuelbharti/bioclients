# The fixtures are live g:GOSt responses. gprofiler_ras.json answered
# NF1, BRAF, KRAS, HRAS, PTPN11, SOS1, RAF1, MAP2K1, NOTAGENE1,
# ENSG00000157764 and SMN1 over GO:BP, REAC, KEGG, WP and FOO with evidence
# codes on. Its `result` was cut to the first six terms of each source, which
# keeps the service order. gprofiler_all_results.json is a custom background
# with all_results on, cut to the root terms and the first four of each source.
# The others are whole responses.

gprofiler_columns <- c(
  "source",
  "term_id",
  "term_name",
  "p_adjusted",
  "significant",
  "term_size",
  "query_size",
  "intersection_size",
  "effective_domain_size",
  "precision",
  "recall",
  "intersection",
  "source_url",
  "data_version"
)

# A request body as the client built it, for the client tests.
gprofiler_capture <- function(env = parent.frame(), response = NULL) {
  response <- response %||% mock_json(read_fixture_text("gprofiler_ras.json"))
  httr2::local_mocked_responses(
    function(req) {
      assign("sent", req, envir = env)
      response
    },
    env = env
  )
}

# --- The parser on the recorded response ---------------------------------------

test_that("the recorded response parses into one row per term", {
  body <- read_fixture("gprofiler_ras.json")
  out <- gprofiler_parse_enrich(body)

  expect_s3_class(out, "tbl_df")
  expect_named(out, gprofiler_columns)
  expect_identical(nrow(out), length(body$result))
  expect_identical(out$term_id[1], "WP:WP2253")
  expect_identical(out$term_name[1], "Pilocytic astrocytoma")
  expect_identical(out$source[1], "WP")
  expect_type(out$p_adjusted, "double")
  expect_type(out$significant, "logical")
  expect_type(out$term_size, "integer")
  expect_true(all(out$significant))
  expect_identical(out$query_size[1], 8L)
  expect_identical(out$intersection_size[1], 7L)
  expect_equal(out$precision[1], 0.875)
})

test_that("rows keep the service order, smallest corrected p-value first", {
  body <- read_fixture("gprofiler_ras.json")
  out <- gprofiler_parse_enrich(body)

  sent <- vapply(body$result, function(rec) rec$native, character(1))
  expect_identical(out$term_id, sent)
  expect_false(is.unsorted(out$p_adjusted))
})

test_that("the data version is on every row", {
  # g:Profiler updates at least twice a year and each update can change the
  # result, so the release that answered travels with each row.
  out <- gprofiler_parse_enrich(read_fixture("gprofiler_ras.json"))
  expect_identical(
    out$data_version,
    rep("e114_eg62_p19_9dc92ac8", nrow(out))
  )
})

test_that("an empty result is NULL, not an error", {
  expect_null(gprofiler_parse_enrich(read_fixture("gprofiler_empty.json")))
  expect_null(gprofiler_parse_enrich(read_fixture("gprofiler_unmapped.json")))
  expect_null(gprofiler_parse_enrich(list(result = list())))
  expect_null(gprofiler_parse_enrich(list()))
  expect_null(gprofiler_parse_enrich(NULL))
})

test_that("a record with no term id is dropped", {
  body <- list(
    result = list(
      list(source = "KEGG", name = "no id"),
      list(source = "KEGG", native = "KEGG:04010", name = "MAPK")
    )
  )
  out <- gprofiler_parse_enrich(body)

  expect_identical(out$term_id, "KEGG:04010")
  expect_identical(out$term_name, "MAPK")
})

# --- Trap: the intersection is positional -------------------------------------

test_that("intersection names the inputs in each term, by position", {
  # Each entry of `intersections` lines up with one gene of `ensgs`, and an
  # empty entry means the gene is not in the term. NF1 is the first gene and
  # is not in KEGG's renal cell carcinoma pathway.
  out <- gprofiler_parse_enrich(read_fixture("gprofiler_ras.json"))
  row <- out[out$term_id == "KEGG:05211", ]

  expect_identical(
    row$intersection,
    "BRAF,KRAS,HRAS,PTPN11,SOS1,RAF1,MAP2K1"
  )
  counts <- lengths(strsplit(out$intersection, ",", fixed = TRUE))
  expect_identical(counts, out$intersection_size)
})

test_that("intersection is NA when the response has no intersections", {
  # Without evidence codes g:Profiler sends no `intersections` at all.
  out <- gprofiler_parse_enrich(read_fixture("gprofiler_mixed_ids.json"))
  expect_true(all(is.na(out$intersection)))
})

test_that("an Ensembl gene is named by the identifier that was sent", {
  body <- list(
    result = list(list(
      source = "KEGG",
      native = "KEGG:04010",
      intersections = list(list("KEGG"), list(), list("KEGG")),
      query = "query_1"
    )),
    meta = list(
      genes_metadata = list(
        query = list(
          query_1 = list(
            mapping = list(nf1 = list("ENSG1"), "4893" = list("ENSG2")),
            ensgs = list("ENSG1", "ENSG2", "ENSG3")
          )
        )
      )
    )
  )
  # ENSG3 has no input behind it, so it keeps its own id.
  expect_identical(gprofiler_parse_enrich(body)$intersection, "nf1,ENSG3")
})

test_that("an intersection that does not line up with the genes is NA", {
  # Three entries for two genes: naming genes by position would name the
  # wrong ones.
  body <- list(
    result = list(list(
      source = "KEGG",
      native = "KEGG:04010",
      intersections = list(list("KEGG"), list(), list("KEGG"))
    )),
    meta = list(
      genes_metadata = list(
        query = list(
          query_1 = list(
            mapping = list(A = list("ENSG1"), B = list("ENSG2")),
            ensgs = list("ENSG1", "ENSG2")
          )
        )
      )
    )
  )
  expect_identical(gprofiler_parse_enrich(body)$intersection, NA_character_)
})

# --- Trap: an input can drop out of the test -------------------------------

test_that("every input sent has a row in the inputs attribute, in order", {
  out <- gprofiler_parse_enrich(read_fixture("gprofiler_ras.json"))
  inputs <- attr(out, "inputs")

  expect_s3_class(inputs, "tbl_df")
  expect_named(inputs, c("input", "status", "ensembl_gene"))
  expect_identical(
    inputs$input,
    c(
      "NF1",
      "BRAF",
      "KRAS",
      "HRAS",
      "PTPN11",
      "SOS1",
      "RAF1",
      "MAP2K1",
      "NOTAGENE1",
      "ENSG00000157764",
      "SMN1"
    )
  )
  expect_identical(
    inputs$status,
    c(rep("mapped", 8), "not_found", "duplicate", "ambiguous")
  )
  expect_identical(inputs$ensembl_gene[1], "ENSG00000196712")
  expect_true(is.na(inputs$ensembl_gene[9]))
})

test_that("an ambiguous input lists every candidate gene", {
  # SMN1 matches two Ensembl genes. g:Profiler leaves it out of the test and
  # out of `mapping`, and names the candidates under `ambiguous`.
  inputs <- attr(
    gprofiler_parse_enrich(read_fixture("gprofiler_ras.json")),
    "inputs"
  )
  expect_identical(
    inputs$ensembl_gene[inputs$input == "SMN1"],
    "ENSG00000172062;ENSG00000205571"
  )
})

test_that("a second spelling of the same gene is a duplicate", {
  # The match ignores case: nf1 maps to NF1, and NF1 after it is reported as
  # a duplicate. A numeric input is an Entrez id: 4893 is NRAS.
  inputs <- attr(
    gprofiler_parse_enrich(read_fixture("gprofiler_mixed_ids.json")),
    "inputs"
  )
  expect_identical(inputs$status[inputs$input == "nf1"], "mapped")
  expect_identical(inputs$status[inputs$input == "NF1"], "duplicate")
  expect_identical(
    inputs$ensembl_gene[inputs$input == "4893"],
    "ENSG00000213281"
  )
})

test_that("an exact repeat is a duplicate, not a second mapping", {
  body <- list(
    result = list(list(source = "GO:BP", native = "GO:0000001")),
    meta = list(
      query_metadata = list(queries = list(query_1 = list("NF1", "NF1"))),
      genes_metadata = list(
        failed = list(),
        ambiguous = setNames(list(), character()),
        duplicates = list("NF1"),
        query = list(
          query_1 = list(
            mapping = list(NF1 = list("ENSG00000196712")),
            ensgs = list("ENSG00000196712")
          )
        )
      )
    )
  )
  inputs <- attr(gprofiler_parse_enrich(body), "inputs")
  expect_identical(inputs$status, c("mapped", "duplicate"))
})

test_that("g:Profiler does not map a versioned Ensembl id", {
  # In the recorded answer the bare id maps to BRAF and the versioned one
  # fails, which is why the client drops the version before sending.
  inputs <- attr(
    gprofiler_parse_enrich(read_fixture("gprofiler_mixed_ids.json")),
    "inputs"
  )
  expect_identical(
    inputs$status[inputs$input == "ENSG00000157764"],
    "mapped"
  )
  expect_identical(
    inputs$status[inputs$input == "ENSG00000157764.14"],
    "not_found"
  )
})

# --- Each row's link points at its own term ---------------------------------

test_that("source_url names the term on its own row, per source", {
  out <- gprofiler_parse_enrich(read_fixture("gprofiler_ras.json"))
  url_of <- function(id) out$source_url[out$term_id == id]

  expect_identical(
    url_of("GO:0010001"),
    "https://www.ebi.ac.uk/QuickGO/term/GO:0010001"
  )
  expect_identical(
    url_of("REAC:R-HSA-5684996"),
    "https://reactome.org/content/detail/R-HSA-5684996"
  )
  expect_identical(url_of("KEGG:05211"), "https://www.kegg.jp/pathway/map05211")
  expect_identical(
    url_of("WP:WP2253"),
    "https://www.wikipathways.org/pathways/WP2253"
  )
  expect_false(anyNA(out$source_url))
})

test_that("the artificial root terms get no link", {
  # With all_results on, KEGG:00000 and WP:000000 come back as terms with a
  # p-value of 1. No page exists for them.
  out <- gprofiler_parse_enrich(read_fixture("gprofiler_all_results.json"))
  roots <- out$term_id %in% c("KEGG:00000", "WP:000000")

  expect_identical(sum(roots), 2L)
  expect_true(all(is.na(out$source_url[roots])))
  expect_false(anyNA(out$source_url[!roots]))
})

test_that("non-significant terms are kept with their flag", {
  # The all_results fixture used a nine-gene background, and nothing passed.
  out <- gprofiler_parse_enrich(read_fixture("gprofiler_all_results.json"))
  expect_true(all(!out$significant))
  expect_true(all(out$effective_domain_size == 9L))
})

test_that("a source with no term page gets NA, and HP links to HPO", {
  body <- list(
    result = list(
      list(source = "TF", native = "TF:M09859"),
      list(source = "MIRNA", native = "MIRNA:hsa-mir-181a-5p"),
      list(source = "HPA", native = "HPA:0100212"),
      list(source = "CORUM", native = "CORUM:5922"),
      list(source = "HP", native = "HP:0012209")
    )
  )
  out <- gprofiler_parse_enrich(body)

  expect_true(all(is.na(out$source_url[1:4])))
  expect_identical(
    out$source_url[5],
    "https://hpo.jax.org/browse/term/HP:0012209"
  )
})

# --- The client: what is sent ------------------------------------------------

test_that("the request body has the shape g:Profiler reads", {
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich(c("NF1", "BRAF"), sources = c("GO:BP", "REAC"))

  expect_identical(sent$url, GPROFILER_URL)
  body <- sent$body$data
  expect_identical(body$organism, "hsapiens")
  expect_identical(body$query, list("NF1", "BRAF"))
  expect_identical(body$sources, list("GO:BP", "REAC"))
  expect_identical(body$user_threshold, 0.05)
  expect_identical(body$significance_threshold_method, "g_SCS")
  expect_identical(body$domain_scope, "annotated")
  expect_false(body$all_results)
  expect_true(body$no_evidences)
  expect_null(body$background)
})

test_that("a list of one stays a JSON array", {
  # httr2 writes a vector of length one as a bare string, and g:Profiler
  # answers 400 for `sources` sent that way.
  skip_if_not_installed("jsonlite")
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich("NF1", sources = "GO:BP")

  json <- as.character(jsonlite::toJSON(sent$body$data, auto_unbox = TRUE))
  expect_match(json, "\"query\":[\"NF1\"]", fixed = TRUE)
  expect_match(json, "\"sources\":[\"GO:BP\"]", fixed = TRUE)
})

test_that("no sources means every source, sent as an empty array", {
  skip_if_not_installed("jsonlite")
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich("NF1")

  json <- as.character(jsonlite::toJSON(sent$body$data, auto_unbox = TRUE))
  expect_match(json, "\"sources\":[]", fixed = TRUE)
})

test_that("a background of one is a string, and a longer one an array", {
  # One string can name a namespace such as AFFY_HG_U133A. The same value
  # as a one-element array is read as a gene, and g:Profiler answers 400.
  skip_if_not_installed("jsonlite")
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich("NF1", background = "AFFY_HG_U133A")
  json <- as.character(jsonlite::toJSON(sent$body$data, auto_unbox = TRUE))
  expect_match(json, "\"background\":\"AFFY_HG_U133A\"", fixed = TRUE)
  expect_identical(sent$body$data$domain_scope, "custom")

  reset_transport()
  gprofiler_enrich("NF1", background = c("NF1", "BRAF", "TP53"))
  expect_identical(sent$body$data$background, list("NF1", "BRAF", "TP53"))
})

test_that("a versioned Ensembl id loses its version before sending", {
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich(c("ENSG00000157764.14", "NF1"))

  expect_identical(sent$body$data$query, list("ENSG00000157764", "NF1"))
})

test_that("any Ensembl gene, transcript or protein id loses its version", {
  # g:Profiler does not map ENSMUSG00000017167.15 either. A symbol with a
  # dot in it is not an Ensembl id and is sent as given.
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich(c(
    "ENSMUSG00000017167.15",
    "ENST00000288602.11",
    "ENSP00000288602.7",
    "ensg00000157764.14",
    "RP11-34P13.7"
  ))

  expect_identical(
    sent$body$data$query,
    list(
      "ENSMUSG00000017167",
      "ENST00000288602",
      "ENSP00000288602",
      "ensg00000157764",
      "RP11-34P13.7"
    )
  )
})

test_that("a numeric Entrez id is written out in full", {
  # as.character(100000) is "1e+05", which is not an Entrez id.
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich(c(7157, 100000, 105377111))

  expect_identical(
    sent$body$data$query,
    list("7157", "100000", "105377111")
  )
})

test_that("a number with a fraction is refused before any request", {
  # Written with 7 significant digits, 12345678.5 is 12345679, another gene.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    stop("no request was expected")
  })

  expect_error(
    gprofiler_enrich(c(12345678.5, 7157, 1.25)),
    "`genes` holds numbers that are not whole: 12345678.5, 1.25.",
    fixed = TRUE
  )
  expect_error(
    gprofiler_enrich("NF1", background = c(7157, 0.5)),
    "`background` holds numbers that are not whole: 0.5.",
    fixed = TRUE
  )
})

test_that("blanks are dropped and duplicates are sent", {
  # g:Profiler reports a duplicate itself, so the client leaves it in.
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich(c(" NF1 ", "", NA, "NF1", "nf1"))

  expect_identical(sent$body$data$query, list("NF1", "NF1", "nf1"))
})

test_that("the switches reach the body", {
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich(
    "NF1",
    threshold = 0.01,
    correction = "fdr",
    domain_scope = "known",
    significant_only = FALSE,
    intersection = TRUE
  )

  body <- sent$body$data
  expect_identical(body$user_threshold, 0.01)
  expect_identical(body$significance_threshold_method, "fdr")
  expect_identical(body$domain_scope, "known")
  expect_true(body$all_results)
  expect_false(body$no_evidences)
})

test_that("the default timeout is 60 seconds, not 20", {
  # A list of thousands of genes can take longer than biohttp's 20 seconds.
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich("NF1")

  expect_identical(sent$options$timeout_ms, 60000)
})

# --- The client: what comes back ---------------------------------------------

test_that("an ok answer carries the version and the left-out inputs", {
  reset_transport()
  gprofiler_capture()

  res <- gprofiler_enrich(
    c("NF1", "BRAF", "KRAS", "NOTAGENE1", "ENSG00000157764", "SMN1"),
    sources = c("GO:BP", "REAC", "KEGG", "WP", "FOO")
  )

  expect_identical(res$status, "ok")
  expect_identical(res$source, "g:Profiler")
  expect_s3_class(res$data, "tbl_df")
  expect_s3_class(attr(res$data, "inputs"), "tbl_df")
  expect_match(res$detail, "e114_eg62_p19_9dc92ac8", fixed = TRUE)
  expect_match(res$detail, "Not found, so left out of the test: NOTAGENE1")
  expect_match(res$detail, "Matched several Ensembl genes.*: SMN1")
  expect_match(res$detail, "earlier input for the same gene: ENSG00000157764")
})

test_that("an unknown source is named in detail", {
  # g:Profiler drops a source it does not know and still answers 200. The
  # recorded answer tested GO:BP, KEGG, REAC and WP, and not FOO.
  reset_transport()
  gprofiler_capture()

  res <- gprofiler_enrich("NF1", sources = c("GO:BP", "FOO", "KEGG"))
  expect_match(res$detail, "not tested: FOO.", fixed = TRUE)

  reset_transport()
  res <- gprofiler_enrich("NF1", sources = c("GO:BP", "KEGG"))
  expect_no_match(res$detail, "not tested")
})

test_that("GO counts as tested when its branches were", {
  # "GO" comes back as GO:MF, GO:CC and GO:BP, so it is not reported as
  # untested. A lower-case source is dropped by g:Profiler and is reported.
  expect_identical(
    gprofiler_untested(c("GO", "go:bp"), c("GO:MF", "GO:CC", "GO:BP")),
    "go:bp"
  )
  expect_identical(gprofiler_untested(character(), "GO:BP"), character())
})

test_that("a long list of left-out inputs is cut short in detail", {
  ids <- paste0("NOTAGENE", 1:25)
  inputs <- tibble::tibble(
    input = ids,
    status = "not_found",
    ensembl_gene = NA_character_
  )
  detail <- gprofiler_detail(list(), inputs, character())
  expect_match(detail, "NOTAGENE20 and 5 more.", fixed = TRUE)
  expect_no_match(detail, "NOTAGENE21", fixed = TRUE)
})

test_that("nothing past the threshold is no_data, with the version", {
  reset_transport()
  gprofiler_capture(
    response = mock_json(read_fixture_text("gprofiler_empty.json"))
  )

  res <- gprofiler_enrich("TTN", sources = "KEGG")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "no term that passes the threshold")
  expect_match(res$detail, "e114_eg62_p19_9dc92ac8", fixed = TRUE)
})

test_that("no input mapped is no_data that names the inputs", {
  reset_transport()
  gprofiler_capture(
    response = mock_json(read_fixture_text("gprofiler_unmapped.json"))
  )

  res <- gprofiler_enrich(c("NOTAGENE1", "NOTAGENE2"))

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "mapped none of the inputs")
  expect_match(res$detail, "NOTAGENE1, NOTAGENE2", fixed = TRUE)
})

test_that("a failed request comes back as the envelope", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    httr2::response(status_code = 500L)
  })

  res <- gprofiler_enrich(c("NF1", "BRAF"), max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$http, 500L)
  expect_identical(res$source, "g:Profiler")
})

test_that("a 400 names the causes g:Profiler sends it for", {
  # biohttp keeps the status and drops g:Profiler's message, so the detail
  # lists the known causes of a 400.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    mock_json('{"message":"Invalid organism: notanorganism"}', status = 400L)
  })

  res <- gprofiler_enrich("NF1", organism = "notanorganism", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$http, 400L)
  expect_match(res$detail, "unknown organism id")
})

# --- The client: caller errors -------------------------------------------------

test_that("no usable identifier never reaches the network", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    stop("no request was expected")
  })

  expect_identical(gprofiler_enrich(character())$status, "no_data")
  expect_identical(gprofiler_enrich(c("", NA, "  "))$status, "no_data")
  expect_identical(gprofiler_enrich(NULL)$status, "no_data")
})

test_that("caller errors stop before any request", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    stop("no request was expected")
  })

  expect_error(
    gprofiler_enrich("NF1", organism = c("hsapiens", "mmusculus")),
    "expects one value"
  )
  expect_error(gprofiler_enrich("NF1", organism = "h sapiens"), "organism id")
  expect_error(gprofiler_enrich("NF1", threshold = 0), "above 0")
  expect_error(gprofiler_enrich("NF1", threshold = 1.5), "above 0")
  expect_error(gprofiler_enrich("NF1", threshold = "0.05"), "above 0")
  expect_error(gprofiler_enrich("NF1", correction = "BH"), "correction")
  expect_error(gprofiler_enrich("NF1", domain_scope = "custom"), "background")
  expect_error(
    gprofiler_enrich("NF1", background = "TP53", domain_scope = "annotated"),
    "custom"
  )
  expect_error(
    gprofiler_enrich("NF1", background = c("", NA)),
    "background"
  )
  expect_error(gprofiler_enrich("NF1", domain_scope = "all"), "domain_scope")
  expect_error(
    gprofiler_enrich("NF1", significant_only = NA),
    "significant_only"
  )
  expect_error(gprofiler_enrich("NF1", intersection = "yes"), "intersection")
  expect_error(gprofiler_enrich(data.frame(g = "NF1")), "vector")
})

test_that("the organism id is sent as given", {
  # Organism ids are case sensitive: g:Profiler answers 400 "Invalid
  # organism: Hsapiens". The client does not change the case.
  reset_transport()
  gprofiler_capture()

  gprofiler_enrich("Nf1", organism = "mmusculus")

  expect_identical(sent$body$data$organism, "mmusculus")
  expect_identical(sent$body$data$query, list("Nf1"))
})
