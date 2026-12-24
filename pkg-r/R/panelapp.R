# Genomics England PanelApp: curated diagnostic gene panels.
#
# The panel index has no working search. `panels/` accepts a `search` parameter
# and answers HTTP 200 to it, but the result is the unfiltered index, so the
# first result is the same panel for every query. [panelapp_all_panels()] walks
# the whole index, and the caller matches panels by name.
#
# Endpoint: https://panelapp.genomicsengland.co.uk/api/v1

PANELAPP_URL <- "https://panelapp.genomicsengland.co.uk/api/v1"
PANELAPP_WEB <- "https://panelapp.genomicsengland.co.uk/panels"

# PanelApp's traffic-light rating. The API sends the number; curators and the
# web interface use the colour. An entry with a 0 is on none of the three
# lists: the web interface gives it a grey badge and the words "No list".
PANELAPP_LEVELS <- c("3" = "green", "2" = "amber", "1" = "red", "0" = "grey")

# The arrays of a panel detail that hold its entries, named by the entity type
# of the rows each one gives. They are read in this order, so the gene rows are
# the first rows of the table.
PANELAPP_ENTITIES <- c(gene = "genes", str = "strs", region = "regions")

#' Turn a PanelApp panel index page into a table
#'
#' Needs no network.
#'
#' @param body A parsed PanelApp `panels/` response.
#'
#' @return A tibble of `id`, `name`, `version`, `disorders` (a list column, as a
#'   panel carries any number), and `source_url`, one row per panel. `NULL` when
#'   the page is empty.
#'
#' @inherit panelapp_panels references
#'
#' @examples
#' body <- list(results = list(
#'   list(id = 255, name = "Neurofibromatosis Type 1",
#'        relevant_disorders = list("NF1"))
#' ))
#' panelapp_parse_index(body)
#'
#' @export
panelapp_parse_index <- function(body) {
  # An index page nests its panels under `results`; a bare list of panels is
  # accepted too, so a caller holding an already-flattened list can reuse this.
  records <- biohttp::pluck_at(body, "results") %||% body
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  id <- col_chr(records, "id")
  keep <- !is.na(id) & nzchar(id)
  if (!any(keep)) {
    return(NULL)
  }
  records <- records[keep]
  # A variable of its own, because tibble() evaluates its columns in order:
  # `id[keep]` written after an `id` column would subset the column again.
  ids <- id[keep]
  tibble::tibble(
    id = ids,
    name = col_chr(records, "name"),
    version = col_chr(records, "version"),
    disorders = lapply(records, function(rec) {
      as.character(unlist(
        biohttp::pluck_at(rec, "relevant_disorders", default = list()),
        use.names = FALSE
      ))
    }),
    source_url = paste0(PANELAPP_WEB, "/", ids, "/")
  )
}

#' Turn a PanelApp panel detail into a table of genes, STRs and regions
#'
#' Needs no network.
#'
#' Every entry on the panel is returned, red included.
#'
#' @section STRs and regions:
#' A panel rates three kinds of entity: genes, short tandem repeats (STRs) and
#' regions, which are copy number variants. Each kind has its own rating. On
#' the amyotrophic lateral sclerosis panel, 263, the gene entry of C9orf72 is
#' red and its repeat expansion, `C9orf72_GGGGCC`, is green. NOP56 is on that
#' panel as an STR and has no gene entry. So read `entity_type` with `level`:
#' the gene rows alone do not show every gene a panel rates green.
#'
#' @section Super panels:
#' A super panel, such as 486, is built from other panels. It lists a gene once
#' for each of those panels that has it, and the levels can differ from one row
#' to the next. `panel_id` and `panel_name` say which panel a row comes from.
#'
#' @param body A parsed PanelApp panel detail response.
#'
#' @return A tibble with one row per entry: the gene rows first, in PanelApp's
#'   order, then the STR rows, then the region rows. `NULL` when the panel has
#'   no entry of any kind. The columns:
#'
#'   * `symbol`: the gene symbol. An STR row carries the symbol of the gene
#'     the repeat is in. An entry with no gene data, which is every region, has
#'     its entity name here, so the column is never `NA`. Use `entity_type` to
#'     keep the rows that name a gene.
#'   * `confidence`: the raw level PanelApp sent.
#'   * `level`: `"green"`, `"amber"` or `"red"`, `"grey"` for a confidence of
#'     0, which PanelApp shows as "No list", and `NA` for anything else.
#'   * `hgnc_id`: the HGNC id of the gene, `NA` on a region row.
#'   * `source_url`: the page of the panel that was parsed.
#'   * `entity_type`: `"gene"`, `"str"` or `"region"`.
#'   * `entity_name`: PanelApp's name for the entry, such as `"AR_CAG"` for an
#'     STR or `"ISCA-37390-Loss"` for a region. On a gene row it is the symbol.
#'   * `panel_id`, `panel_name`: on a super panel, the panel the row comes
#'     from. `NA` on any other panel.
#'
#' @inherit panelapp_panels references
#'
#' @examples
#' body <- list(id = 255, genes = list(
#'   list(
#'     entity_name = "NF1",
#'     gene_data = list(gene_symbol = "NF1", hgnc_id = "HGNC:7765"),
#'     confidence_level = "3"
#'   )
#' ))
#' panelapp_parse_panel(body)
#'
#' @export
panelapp_parse_panel <- function(body) {
  source_url <- paste0(PANELAPP_WEB, "/", chr_at(body, "id"), "/")
  tables <- lapply(names(PANELAPP_ENTITIES), function(type) {
    panelapp_entity_rows(
      biohttp::pluck_at(body, PANELAPP_ENTITIES[[type]]),
      type,
      source_url
    )
  })
  tables <- Filter(Negate(is.null), tables)
  if (length(tables) == 0) {
    return(NULL)
  }
  do.call(rbind, tables)
}

# The rows of one of a panel's arrays: `genes`, `strs` or `regions`. NULL when
# the array is absent, empty, or holds no entry with a name.
panelapp_entity_rows <- function(entries, type, source_url) {
  if (is.null(entries) || length(entries) == 0) {
    return(NULL)
  }
  # An STR entry has the gene the repeat is in as its `gene_data`. A region
  # has no `gene_data`, and `entity_name` is the only name there is, so it
  # stands in for the symbol. The column then has no NA, and a comparison
  # such as `symbol == "NF1"` stays TRUE or FALSE on every row.
  name <- col_chr(entries, "entity_name")
  symbol <- col_chr(entries, "gene_data", "gene_symbol")
  symbol[is.na(symbol)] <- name[is.na(symbol)]
  keep <- !is.na(symbol) & nzchar(symbol)
  if (!any(keep)) {
    return(NULL)
  }
  confidence <- col_chr(entries, "confidence_level")[keep]
  tibble::tibble(
    symbol = symbol[keep],
    confidence = confidence,
    level = unname(PANELAPP_LEVELS[confidence]),
    hgnc_id = col_chr(entries, "gene_data", "hgnc_id")[keep],
    source_url = source_url,
    entity_type = type,
    entity_name = name[keep],
    # Only an entry of a super panel has `panel`, the panel it comes from.
    panel_id = col_chr(entries, "panel", "id")[keep],
    panel_name = col_chr(entries, "panel", "name")[keep]
  )
}

#' One page of the PanelApp panel index
#'
#' @param page The 1-based page number.
#' @param page_size Panels per page.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a list of `panels` (the tibble
#'   from [panelapp_parse_index()]) and `has_more`, which is `TRUE` when
#'   PanelApp sent a `next` link.
#'
#' @references
#' Martin et al. (2019). PanelApp crowdsources expert knowledge to establish
#' consensus diagnostic gene panels. Nature Genetics 51(11), 1560-1565.
#' \doi{10.1038/s41588-019-0528-2}
#'
#' Service documentation: <https://panelapp.genomicsengland.co.uk/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(panelapp_panels())$panels
#' }
#'
#' @export
panelapp_panels <- function(page = 1, page_size = 100, ...) {
  res <- biohttp::get_json(
    PANELAPP_URL,
    path = "panels/",
    query = list(page = page, page_size = page_size),
    source = "PanelApp",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- panelapp_parse_index(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "PanelApp",
      http = res$http,
      detail = paste0("PanelApp returned no panels on page ", page)
    ))
  }
  biohttp::status_ok(
    data = list(
      panels = parsed,
      has_more = !biohttp::is_blank(
        biohttp::pluck_at(res$data, "next", default = NULL)
      )
    ),
    source = "PanelApp",
    http = res$http
  )
}

#' The whole PanelApp panel index
#'
#' Walks the paginated index and stacks the pages. The walk stops after
#' `max_pages` pages, so it always ends.
#'
#' @param max_pages Maximum pages to fetch.
#' @param page_size Panels per page.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble from
#'   [panelapp_parse_index()], stacked across pages. A page that fails after the
#'   first is where the walk stops, keeping what was already collected; a
#'   failure on the first page is returned as-is.
#'
#' @inherit panelapp_panels references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(panelapp_all_panels(max_pages = 2))
#' }
#'
#' @export
panelapp_all_panels <- function(max_pages = 6, page_size = 100, ...) {
  pages <- list()
  http <- NA_integer_
  for (page in seq_len(max_pages)) {
    res <- panelapp_panels(page = page, page_size = page_size, ...)
    if (!isTRUE(res$ok)) {
      # Nothing collected yet means the index itself is unreachable, which the
      # caller needs to see. A later failure still leaves a usable partial
      # index, and truncating it is what max_pages does anyway.
      if (page == 1) {
        return(res)
      }
      break
    }
    http <- res$http
    pages[[length(pages) + 1]] <- res$data$panels
    if (!isTRUE(res$data$has_more)) {
      break
    }
  }
  if (length(pages) == 0) {
    return(biohttp::status_no_data(
      source = "PanelApp",
      http = http,
      detail = "PanelApp returned no panels"
    ))
  }
  biohttp::status_ok(
    data = do.call(rbind, pages),
    source = "PanelApp",
    http = http
  )
}

#' The genes, STRs and regions on one PanelApp panel
#'
#' The result has a row for each gene, each short tandem repeat (STR) and each
#' region the panel rates. The rating of a gene can sit on its STR entry and
#' not on its gene entry, so filter on `entity_type` only when the gene entries
#' are all that is wanted. See [panelapp_parse_panel()].
#'
#' @param panel_id A PanelApp panel id, for example `255`.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [panelapp_parse_panel()].
#'
#' @inherit panelapp_panels references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(panelapp_panel(255))
#' }
#'
#' @export
panelapp_panel <- function(panel_id, ...) {
  id <- trimws(as.character(panel_id %||% ""))
  # The id goes straight into the path, so anything that is not a number is
  # refused before a request is made.
  if (!grepl("^[0-9]+$", id)) {
    return(biohttp::status_no_data(
      source = "PanelApp",
      detail = "a numeric PanelApp panel id is required"
    ))
  }
  res <- biohttp::get_json(
    PANELAPP_URL,
    path = paste0("panels/", id, "/"),
    source = "PanelApp",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- panelapp_parse_panel(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "PanelApp",
      http = res$http,
      detail = paste0("PanelApp panel ", id, " has no genes, STRs or regions")
    ))
  }
  biohttp::status_ok(data = parsed, source = "PanelApp", http = res$http)
}
