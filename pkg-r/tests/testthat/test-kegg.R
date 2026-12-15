# --- Helpers -----------------------------------------------------------------

# A mocked KEGG answer. KEGG sends text/plain, never JSON.
mock_kegg <- function(body = "", status = 200L) {
  httr2::response(
    status_code = status,
    headers = list(`content-type` = "text/plain; charset=utf-8"),
    body = charToRaw(body)
  )
}

# The lines of a stored /list body whose ids the request asked for, the way
# KEGG answers /list/<id>+<id>: only the ids it knows, and a 404 when it knows
# none of them.
mock_kegg_list <- function(req, fixture) {
  wanted <- strsplit(sub(".*/list/", "", req$url), "+", fixed = TRUE)[[1]]
  lines <- strsplit(read_fixture_text(fixture), "\n")[[1]]
  hit <- lines[sub("\t.*$", "", lines) %in% wanted]
  if (length(hit) == 0) {
    return(mock_kegg(status = 404L))
  }
  mock_kegg(paste0(paste(hit, collapse = "\n"), "\n"))
}

# --- The gene-to-pathway parser ----------------------------------------------

test_that("the NF1 fixture parses into named pathways", {
  out <- kegg_parse_pathways(
    read_fixture_text("kegg_link_pathway_nf1.txt"),
    read_fixture_text("kegg_list_pathway_hsa.txt")
  )

  expect_s3_class(out, "tbl_df")
  expect_identical(out$pathway_id, c("hsa01521", "hsa04010", "hsa04014"))
  expect_identical(
    out$name,
    c(
      "EGFR tyrosine kinase inhibitor resistance",
      "MAPK signaling pathway",
      "Ras signaling pathway"
    )
  )
  expect_identical(unique(out$entrez), "4763")
  expect_identical(
    out$source_url[2],
    "https://www.kegg.jp/pathway/hsa04010"
  )
})

test_that("names match although /link and /list write ids differently", {
  # /link writes path:hsa04010 and /list writes hsa04010. Matching the raw
  # strings would leave every name NA.
  links <- read_fixture_text("kegg_link_pathway_nf1.txt")
  names <- read_fixture_text("kegg_list_pathway_hsa.txt")
  expect_match(links, "path:hsa04010", fixed = TRUE)
  expect_no_match(names, "path:", fixed = TRUE)

  out <- kegg_parse_pathways(links, names)
  expect_false(anyNA(out$name))
})

test_that("only the trailing organism is removed from a pathway name", {
  # Many KEGG names have " - " inside them. Splitting on it would cut this one
  # down to "Glycosaminoglycan biosynthesis".
  names <- read_fixture_text("kegg_list_pathway_hsa.txt")
  expect_match(names, "Homo sapiens (human)", fixed = TRUE)

  out <- kegg_parse_pathways("hsa:1\tpath:hsa00532", names)
  expect_identical(
    out$name,
    "Glycosaminoglycan biosynthesis - chondroitin sulfate / dermatan sulfate"
  )
})

test_that("a pathway the list does not name keeps its row", {
  out <- kegg_parse_pathways(
    "hsa:1\tpath:hsa04010\nhsa:1\tpath:hsa99999",
    "hsa04010\tMAPK signaling pathway - Homo sapiens (human)"
  )
  expect_identical(out$pathway_id, c("hsa04010", "hsa99999"))
  expect_identical(out$name, c("MAPK signaling pathway", NA))
})

test_that("without the list every name is NA", {
  out <- kegg_parse_pathways(read_fixture_text("kegg_link_pathway_nf1.txt"))
  expect_identical(nrow(out), 3L)
  expect_true(all(is.na(out$name)))
})

test_that("an empty body is NULL, not an error", {
  # KEGG answers an unknown gene with a 200 and a body of one newline.
  expect_null(kegg_parse_pathways("\n"))
  expect_null(kegg_parse_pathways(""))
  expect_null(kegg_parse_pathways(NULL))
  expect_null(kegg_parse_pathways(NA_character_))
  expect_null(kegg_parse_pathways("a line with no tab"))
})

test_that("Windows line endings parse the same", {
  out <- kegg_parse_pathways(
    "hsa:4763\tpath:hsa04010\r\nhsa:4763\tpath:hsa04014\r\n",
    "hsa04010\tMAPK signaling pathway - Homo sapiens (human)\r\n"
  )
  expect_identical(out$pathway_id, c("hsa04010", "hsa04014"))
  expect_identical(out$name[1], "MAPK signaling pathway")
})

# --- The pathway-to-compound parser ------------------------------------------

test_that("the map00010 fixture parses into named compounds", {
  out <- kegg_parse_compounds(
    read_fixture_text("kegg_link_compound_map00010.txt"),
    read_fixture_text("kegg_list_compound_map00010.txt")
  )

  expect_s3_class(out, "tbl_df")
  expect_identical(nrow(out), 31L)
  expect_identical(unique(out$pathway_id), "map00010")
  expect_false(anyNA(out$name))
  pyruvate <- out[out$compound_id == "C00022", ]
  expect_identical(pyruvate$name, "Pyruvate")
  expect_identical(
    pyruvate$synonyms,
    "Pyruvic acid; 2-Oxopropanoate; 2-Oxopropanoic acid; Pyroracemic acid"
  )
  expect_identical(pyruvate$source_url, "https://www.kegg.jp/entry/C00022")
})

test_that("a compound with one name has NA synonyms", {
  # C00267 is listed as "alpha-D-Glucose" alone, with no "; ".
  out <- kegg_parse_compounds(
    read_fixture_text("kegg_link_compound_map00010.txt"),
    read_fixture_text("kegg_list_compound_map00010.txt")
  )
  glucose <- out[out$compound_id == "C00267", ]
  expect_identical(glucose$name, "alpha-D-Glucose")
  expect_identical(glucose$synonyms, NA_character_)
})

test_that("compound names match although /link writes cpd:", {
  links <- read_fixture_text("kegg_link_compound_map00010.txt")
  expect_match(links, "cpd:C00022", fixed = TRUE)

  out <- kegg_parse_compounds(links, "C00022\tPyruvate")
  expect_identical(out$name[out$compound_id == "C00022"], "Pyruvate")
  expect_identical(sum(!is.na(out$name)), 1L)
})

test_that("an empty compound body is NULL", {
  expect_null(kegg_parse_compounds("\n"))
  expect_null(kegg_parse_compounds(NULL))
})

# --- kegg_gene_pathways() ----------------------------------------------------

test_that("the gene goes into /link with the hsa prefix, then the list", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_pathway_nf1.txt"))
    } else {
      mock_kegg(read_fixture_text("kegg_list_pathway_hsa.txt"))
    }
  })

  res <- kegg_gene_pathways(" 4763 ")

  expect_identical(
    urls,
    c(
      "https://rest.kegg.jp/link/pathway/hsa:4763",
      "https://rest.kegg.jp/list/pathway/hsa"
    )
  )
  expect_identical(res$status, "ok")
  expect_identical(res$data$name[2], "MAPK signaling pathway")
})

test_that("the pathway list is fetched once for several genes", {
  # /list/hsa04010 answers 404, so the names come from the whole human list,
  # and biohttp's cache means a second gene costs only its /link call.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg("hsa:1\tpath:hsa04010\n")
    } else {
      mock_kegg(read_fixture_text("kegg_list_pathway_hsa.txt"))
    }
  })

  kegg_gene_pathways(4763)
  kegg_gene_pathways(7157)

  expect_identical(sum(grepl("/list/", urls, fixed = TRUE)), 1L)
  expect_identical(sum(grepl("/link/", urls, fixed = TRUE)), 2L)
  expect_false(any(grepl("/list/hsa", urls, fixed = TRUE)))
})

test_that("a large numeric id is written out in full", {
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_kegg("\n")
  })

  kegg_gene_pathways(1e8)

  expect_identical(url, "https://rest.kegg.jp/link/pathway/hsa:100000000")
})

test_that("leading zeros are dropped from the Entrez id", {
  # KEGG has nothing for hsa:0004763.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_kegg("\n")
  })

  kegg_gene_pathways("0004763")

  expect_identical(url, "https://rest.kegg.jp/link/pathway/hsa:4763")
})

test_that("an empty 200 is no_data, and the list is never asked for", {
  # KEGG answers an id it does not know with a 200 and one newline, not a 404.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_kegg("\n")
  })

  res <- kegg_gene_pathways(999999999)

  expect_identical(res$status, "no_data")
  expect_identical(res$http, 200L)
  expect_match(res$detail, "hsa:999999999", fixed = TRUE)
  expect_length(urls, 1L)
})

test_that("a 400 comes back as the failing envelope", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_kegg(status = 400L))

  res <- kegg_gene_pathways(4763)

  expect_false(res$ok)
  expect_identical(res$status, "error")
  expect_identical(res$http, 400L)
})

test_that("a failed list request comes back as its envelope", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_pathway_nf1.txt"))
    } else {
      mock_kegg(status = 500L)
    }
  })

  res <- kegg_gene_pathways(4763, max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$http, 500L)
})

test_that("a 404 on the list leaves the names NA", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_pathway_nf1.txt"))
    } else {
      mock_kegg(status = 404L)
    }
  })

  res <- kegg_gene_pathways(4763)

  expect_identical(res$status, "ok")
  expect_identical(nrow(res$data), 3L)
  expect_true(all(is.na(res$data$name)))
})

test_that("no usable Entrez id never reaches the network", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    stop("no request should be made")
  })

  for (bad in list(NULL, NA, "", "  ", "NF1", "hsa:4763", 1.5, -3, "000")) {
    expect_identical(kegg_gene_pathways(bad)$status, "no_data")
  }
})

test_that("several ids are a caller error", {
  expect_error(kegg_gene_pathways(c(4763, 7157)), "`entrez` expects one value")
})

test_that("the default throttle is KEGG's 3 calls a second", {
  expect_identical(KEGG_THROTTLE, list(capacity = 3, fill_time_s = 1))
  expect_identical(
    eval(formals(kegg_gene_pathways)$throttle),
    KEGG_THROTTLE
  )
  expect_identical(
    eval(formals(kegg_pathway_compounds)$throttle),
    KEGG_THROTTLE
  )
})

# Answers each KEGG request from the fixtures and records the name of the
# throttle bucket it carries, NA for a request sent without a throttle.
kegg_throttle_mock <- function(seen) {
  function(req) {
    seen$buckets <- c(seen$buckets, req$policies$throttle_realm %||% NA)
    if (grepl("/link/pathway/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_pathway_nf1.txt"))
    } else if (grepl("/link/compound/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_compound_map00010.txt"))
    } else if (grepl("/list/pathway/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_list_pathway_hsa.txt"))
    } else {
      mock_kegg_list(req, "kegg_list_compound_map00010.txt")
    }
  }
}

test_that("every request is throttled by default", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(kegg_throttle_mock(seen))

  kegg_gene_pathways(4763)
  kegg_pathway_compounds("map00010")

  # The gene takes /link and /list. The map takes /link and four name chunks.
  expect_length(seen$buckets, 7L)
  expect_false(anyNA(seen$buckets))
})

test_that("a caller's throttle reaches every request", {
  reset_transport()
  seen <- new.env()
  httr2::local_mocked_responses(kegg_throttle_mock(seen))
  mine <- list(capacity = 100, fill_time_s = 1, realm = "kegg-test")

  kegg_gene_pathways(4763, throttle = mine)
  kegg_pathway_compounds("map00010", throttle = mine)

  expect_identical(seen$buckets, rep("kegg-test", 7L))
})

# --- kegg_pathway_compounds() ------------------------------------------------

test_that("a human map is sent as the reference map", {
  # /link/compound/hsa00010 answers an empty 200. The compounds hang off
  # map00010.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_compound_map00010.txt"))
    } else {
      mock_kegg_list(req, "kegg_list_compound_map00010.txt")
    }
  })

  res <- kegg_pathway_compounds("hsa00010")

  expect_identical(urls[1], "https://rest.kegg.jp/link/compound/map00010")
  expect_identical(res$status, "ok")
  expect_identical(nrow(res$data), 31L)
  expect_false(anyNA(res$data$name))
})

test_that("names are asked for in chunks of at most 10 ids", {
  # The manual caps /list at 10 ids. /get over the cap drops entries silently.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_compound_map00010.txt"))
    } else {
      mock_kegg_list(req, "kegg_list_compound_map00010.txt")
    }
  })

  kegg_pathway_compounds("map00010")

  lists <- urls[grepl("/list/", urls, fixed = TRUE)]
  sizes <- lengths(strsplit(sub(".*/list/", "", lists), "+", fixed = TRUE))
  expect_identical(sizes, c(10L, 10L, 10L, 1L))
  expect_false(any(grepl("list/compound", lists, fixed = TRUE)))
})

test_that("a map with more than 50 compounds reads the whole list once", {
  # map00590 links 79 compounds, which would be 8 chunks.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_compound_map00590.txt"))
    } else {
      mock_kegg(read_fixture_text("kegg_list_compound_trimmed.txt"))
    }
  })

  res <- kegg_pathway_compounds("map00590")

  expect_identical(
    urls,
    c(
      "https://rest.kegg.jp/link/compound/map00590",
      "https://rest.kegg.jp/list/compound"
    )
  )
  expect_identical(nrow(res$data), 79L)
  expect_false(anyNA(res$data$name))
})

test_that("the whole compound list is fetched once for two large maps", {
  # biohttp caches the list, so a second large map costs only its /link
  # call. The mock serves the map00590 links for both maps.
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_compound_map00590.txt"))
    } else {
      mock_kegg(read_fixture_text("kegg_list_compound_trimmed.txt"))
    }
  })

  first <- kegg_pathway_compounds("map00590")
  second <- kegg_pathway_compounds("map00591")

  expect_identical(
    urls,
    c(
      "https://rest.kegg.jp/link/compound/map00590",
      "https://rest.kegg.jp/list/compound",
      "https://rest.kegg.jp/link/compound/map00591"
    )
  )
  expect_identical(second$status, "ok")
  expect_identical(second$data$name, first$data$name)
  expect_false(anyNA(second$data$name))
})

test_that("a chunk KEGG knows none of is a gap in the names, not a failure", {
  # /list answers 404 when it knows none of the ids asked for.
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg("path:map00010\tcpd:C00022\npath:map00010\tcpd:C99999\n")
    } else {
      mock_kegg(status = 404L)
    }
  })

  res <- kegg_pathway_compounds("map00010")

  expect_identical(res$status, "ok")
  expect_identical(res$data$compound_id, c("C00022", "C99999"))
  expect_true(all(is.na(res$data$name)))
})

test_that("a failed name request comes back as its envelope", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    if (grepl("/link/", req$url, fixed = TRUE)) {
      mock_kegg(read_fixture_text("kegg_link_compound_map00010.txt"))
    } else {
      mock_kegg(status = 500L)
    }
  })

  res <- kegg_pathway_compounds("map00010", max_tries = 1)

  expect_false(res$ok)
  expect_identical(res$http, 500L)
})

test_that("a map with no compounds is no_data, with no name request", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_kegg("\n")
  })

  res <- kegg_pathway_compounds("map99999")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "map99999", fixed = TRUE)
  expect_length(urls, 1L)
})

test_that("a 400 on the link comes back as the failing envelope", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_kegg(status = 400L))

  res <- kegg_pathway_compounds("map00010")

  expect_identical(res$status, "error")
  expect_identical(res$http, 400L)
})

test_that("every form of a pathway id asks for the same map", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_kegg("\n")
  })

  for (id in c("hsa00010", "path:hsa00010", "MAP00010", " 00010 ", "ko00010")) {
    kegg_pathway_compounds(id)
  }

  expect_identical(
    unique(urls),
    "https://rest.kegg.jp/link/compound/map00010"
  )
})

test_that("no usable pathway id never reaches the network", {
  reset_transport()
  httr2::local_mocked_responses(function(req) {
    stop("no request should be made")
  })

  for (bad in list(NULL, NA, "", "hsa0001", "hsa000100", "glycolysis", "a/b")) {
    expect_identical(kegg_pathway_compounds(bad)$status, "no_data")
  }
})

test_that("several pathways are a caller error", {
  expect_error(
    kegg_pathway_compounds(c("hsa00010", "hsa00020")),
    "`pathway` expects one value"
  )
})
