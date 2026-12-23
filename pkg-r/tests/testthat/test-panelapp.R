# --- The recorded fixture ---------------------------------------------------

test_that("the recorded PanelApp fixture parses as expected", {
  body <- read_fixture("panelapp_panel.json")
  out <- panelapp_parse_panel(body)

  expect_s3_class(out, "tbl_df")
  expect_identical(out$symbol[1], "NF1")
  expect_identical(out$hgnc_id[1], "HGNC:7765")
  expect_match(out$source_url[1], "/panels/255/", fixed = TRUE)
})

# --- The confidence level is returned, not converted -------------------------

test_that("every gene comes back, red included", {
  # Red genes are kept. Whether to hide them is the caller's choice.
  body <- read_fixture("panelapp_panel.json")
  out <- panelapp_parse_panel(body)

  expect_identical(nrow(out), 4L)
  expect_true("LZTR1" %in% out$symbol)
})

test_that("the traffic-light level is named, not weighted", {
  body <- read_fixture("panelapp_panel.json")
  out <- panelapp_parse_panel(body)

  expect_identical(out$confidence, c("3", "3", "2", "1"))
  expect_identical(out$level, c("green", "green", "amber", "red"))
  expect_type(out$level, "character")
})

test_that("an unknown confidence level is NA instead of a guess", {
  body <- list(
    id = 1,
    genes = list(
      list(entity_name = "A", confidence_level = "9"),
      list(entity_name = "B", confidence_level = "3")
    )
  )
  out <- panelapp_parse_panel(body)

  expect_identical(out$level, c(NA_character_, "green"))
})

test_that("a confidence of 0 is grey", {
  # PanelApp's own pages show such an entry with a grey badge and the words
  # "No list". ANXA11 on the ALS panel is one.
  body <- read_fixture("panelapp_panel_263.json")
  out <- panelapp_parse_panel(body)
  row <- out[out$entity_name == "ANXA11", ]

  expect_identical(row$confidence, "0")
  expect_identical(row$level, "grey")
})

# --- STRs and regions --------------------------------------------------------

test_that("STR entries follow the genes and carry their own level", {
  # On the ALS panel the rating of C9orf72 sits on its repeat expansion: the
  # gene entry is red and the STR entry is green. NOP56 has an STR entry and
  # no gene entry.
  body <- read_fixture("panelapp_panel_263.json")
  out <- panelapp_parse_panel(body)

  expect_identical(nrow(out), 11L)
  expect_identical(out$entity_type, rep(c("gene", "str"), c(7L, 4L)))

  c9 <- out[out$symbol == "C9orf72", ]
  expect_identical(c9$entity_type, c("gene", "str"))
  expect_identical(c9$entity_name, c("C9orf72", "C9orf72_GGGGCC"))
  expect_identical(c9$level, c("red", "green"))
  expect_identical(c9$hgnc_id, c("HGNC:28337", "HGNC:28337"))

  nop56 <- out[out$symbol == "NOP56", ]
  expect_identical(nop56$entity_type, "str")
  expect_identical(nop56$entity_name, "NOP56_GGCCTG")
  expect_identical(nop56$level, "green")
  expect_identical(nop56$hgnc_id, "HGNC:15911")
})

test_that("gene rows come first, in the order PanelApp lists them", {
  body <- read_fixture("panelapp_panel_263.json")
  out <- panelapp_parse_panel(body)
  genes <- out[out$entity_type == "gene", ]

  expect_identical(
    genes$symbol,
    c("ALS2", "SOD1", "NEFH", "AR", "ATXN2", "C9orf72", "ANXA11")
  )
  expect_identical(genes$entity_name, genes$symbol)
  expect_identical(genes$confidence, c("3", "3", "2", "1", "1", "1", "0"))
  expect_identical(utils::head(out, 7L), genes)
  expect_match(out$source_url, "/panels/263/", fixed = TRUE, all = TRUE)
})

test_that("a region row has its name and level, and no HGNC id", {
  # A region has no gene data. Its name stands in for the symbol, as it does
  # on a gene entry with no gene data, so the symbol column has no NA.
  body <- read_fixture("panelapp_panel_486.json")
  out <- panelapp_parse_panel(body)
  regions <- out[out$entity_type == "region", ]

  expect_identical(regions$entity_name, c("ISCA-37390-Loss", "ISCA-37392-Gain"))
  expect_identical(regions$symbol, regions$entity_name)
  expect_false(anyNA(out$symbol))
  expect_identical(regions$hgnc_id, c(NA_character_, NA_character_))
  expect_identical(regions$level, c("green", "green"))
  expect_identical(
    unique(out$entity_type),
    c("gene", "str", "region")
  )
})

test_that("a panel with STRs and no genes is not empty", {
  body <- list(
    id = 1,
    genes = list(),
    strs = list(list(
      entity_name = "AR_CAG",
      gene_data = list(gene_symbol = "AR", hgnc_id = "HGNC:644"),
      confidence_level = "3"
    ))
  )
  out <- panelapp_parse_panel(body)

  expect_identical(out$symbol, "AR")
  expect_identical(out$entity_type, "str")
  expect_identical(out$entity_name, "AR_CAG")
})

# --- Super panels ------------------------------------------------------------

test_that("each row of a super panel names the panel it comes from", {
  # Panel 486 is built from other panels and lists a gene once per panel that
  # has it. ARID1B is green on three of them, amber on Clefting and red on
  # Skeletal dysplasia. The rows cannot be told from each other without the
  # panel.
  body <- read_fixture("panelapp_panel_486.json")
  out <- panelapp_parse_panel(body)
  arid1b <- out[out$symbol == "ARID1B", ]

  expect_identical(nrow(arid1b), 5L)
  expect_identical(arid1b$panel_id, c("484", "402", "285", "81", "309"))
  expect_identical(
    arid1b$panel_name,
    c(
      "DDG2P",
      "Early onset or syndromic epilepsy",
      "Intellectual disability",
      "Clefting",
      "Skeletal dysplasia"
    )
  )
  expect_identical(arid1b$level, c("green", "green", "green", "amber", "red"))
  expect_false(anyNA(out$panel_id))
  # The link goes to the panel that was asked for.
  expect_match(out$source_url, "/panels/486/", fixed = TRUE, all = TRUE)
})

test_that("an ordinary panel has NA for the panel columns", {
  body <- read_fixture("panelapp_panel_263.json")
  out <- panelapp_parse_panel(body)

  expect_true(all(is.na(out$panel_id)))
  expect_true(all(is.na(out$panel_name)))
  expect_type(out$panel_id, "character")
  expect_type(out$panel_name, "character")
})

test_that("the entity and panel columns follow the other five", {
  body <- read_fixture("panelapp_panel.json")
  out <- panelapp_parse_panel(body)

  expect_named(
    out,
    c(
      "symbol",
      "confidence",
      "level",
      "hgnc_id",
      "source_url",
      "entity_type",
      "entity_name",
      "panel_id",
      "panel_name"
    )
  )
})

# --- Entity naming -----------------------------------------------------------

test_that("an entry with no gene_data falls back to entity_name", {
  # Panels carry regions and STRs alongside genes, and those have no gene_data.
  body <- list(
    id = 1,
    genes = list(
      list(entity_name = "ISCA-37421", confidence_level = "3"),
      list(
        entity_name = "NF1",
        gene_data = list(gene_symbol = "NF1"),
        confidence_level = "3"
      )
    )
  )
  out <- panelapp_parse_panel(body)

  expect_identical(out$symbol, c("ISCA-37421", "NF1"))
})

test_that("a panel with no genes is NULL", {
  expect_null(panelapp_parse_panel(list(id = 1, genes = list())))
  expect_null(panelapp_parse_panel(list()))
})

# --- The index ---------------------------------------------------------------

test_that("an index page parses, and a bare list of panels does too", {
  page <- list(
    results = list(
      list(
        id = 255,
        name = "Neurofibromatosis Type 1",
        version = "1.12",
        relevant_disorders = list("Neurofibromatosis type 1", "NF1")
      )
    )
  )
  out <- panelapp_parse_index(page)

  expect_identical(out$id, "255")
  expect_identical(out$disorders[[1]], c("Neurofibromatosis type 1", "NF1"))
  expect_identical(panelapp_parse_index(page$results)$id, "255")
})

test_that("each panel's source_url carries its own id", {
  # tibble() evaluates columns in order, so a URL built from `id[keep]` after
  # the `id` column exists subsets the ids twice. That only shows once a
  # record without an id has been dropped.
  page <- list(
    results = list(
      list(id = 1, name = "A"),
      list(name = "no id"),
      list(id = 2, name = "B"),
      list(id = 3, name = "C")
    )
  )
  out <- panelapp_parse_index(page)

  expect_identical(out$id, c("1", "2", "3"))
  expect_identical(basename(out$source_url), out$id)
})

test_that("a panel with no relevant disorders gets an empty vector", {
  out <- panelapp_parse_index(list(results = list(list(id = 1, name = "X"))))

  expect_identical(out$disorders[[1]], character())
})

# --- Trap: the index search parameter does not filter ------------------------

test_that("no search parameter is sent to the index", {
  # panels/ accepts `search` and answers 200 to it, but returns the unfiltered
  # index. A client that sent a disease name there and read the first result
  # would get whichever panel sorts first, for every query.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"results":[{"id":1,"name":"X"}],"next":null}')
  })

  panelapp_panels()

  expect_false(grepl("search", url, fixed = TRUE))
  expect_match(url, "page=1", fixed = TRUE)
})

test_that("the walk follows next and stops when it is absent", {
  reset_transport()
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    if (grepl("page=1", req$url, fixed = TRUE)) {
      return(mock_json(
        '{"results":[{"id":1,"name":"A"}],"next":"https://x/?page=2"}'
      ))
    }
    mock_json('{"results":[{"id":2,"name":"B"}],"next":null}')
  })

  out <- biohttp::body_or_null(panelapp_all_panels())

  expect_length(urls, 2)
  expect_identical(out$id, c("1", "2"))
})

test_that("the walk is capped even when next never runs out", {
  reset_transport()
  n <- 0L
  httr2::local_mocked_responses(function(req) {
    n <<- n + 1L
    mock_json('{"results":[{"id":1,"name":"A"}],"next":"https://x/?page=99"}')
  })

  panelapp_all_panels(max_pages = 3)

  expect_identical(n, 3L)
})

test_that("a failure on the first page is returned, not swallowed", {
  reset_transport()
  httr2::local_mocked_responses(function(req) mock_json("boom", status = 500L))

  expect_false(isTRUE(panelapp_all_panels()$ok))
})

# --- The detail client -------------------------------------------------------

test_that("a non-numeric panel id is refused, not pasted into the path", {
  reset_transport()
  res <- panelapp_panel("255/../../admin")

  expect_identical(res$status, "no_data")
  expect_match(res$detail, "numeric")
})

test_that("the panel path keeps its trailing slash", {
  # PanelApp redirects a path without one, which costs a round trip on every
  # lookup.
  reset_transport()
  url <- NULL
  httr2::local_mocked_responses(function(req) {
    url <<- req$url
    mock_json('{"id":255,"genes":[]}')
  })

  panelapp_panel(255)

  expect_match(url, "/panels/255/", fixed = TRUE)
})

test_that("a blank id never reaches the network", {
  reset_transport()
  expect_identical(panelapp_panel("")$status, "no_data")
  expect_identical(panelapp_panel(NULL)$status, "no_data")
})

test_that("panelapp_panel returns the STR rows of a panel", {
  reset_transport()
  fixture <- read_fixture_text("panelapp_panel_263.json")
  httr2::local_mocked_responses(function(req) mock_json(fixture))

  res <- panelapp_panel(263)

  expect_identical(res$status, "ok")
  out <- biohttp::body_or_null(res)
  expect_identical(sum(out$entity_type == "str"), 4L)
  expect_identical(
    out$level[out$entity_name == "AR_CAG"],
    "green"
  )
})
