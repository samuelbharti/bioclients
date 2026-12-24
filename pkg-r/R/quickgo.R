# QuickGO: Gene Ontology annotations for a gene product.
#
# One GET to annotation/search per page, keyed by UniProt accession as
# `geneProductId=UniProtKB:<acc>`. Resolve a symbol first with [mygene_gene()]
# and read its `uniprot` column.
#
# QuickGO sends one line per piece of evidence, so a term comes back once for
# each piece that supports it, and a gene with 20 distinct functions can
# arrive as 100 lines. Counting the raw lines overstates how many things a
# gene is annotated to. The lines are collapsed to distinct `go_id`, and the
# row of a term lists the evidence codes and references of all its lines.
#
# A line whose qualifier starts with NOT says the gene product does not have
# the function. A term that has only such lines is kept, with `negated` set
# to TRUE, so it cannot be read as a positive annotation.
#
# Without `includeFields=goName` QuickGO returns the GO id and no label, which
# is enough to count terms and not enough to read them.
#
# QuickGO sends at most 200 lines per page and answers HTTP 400 to a larger
# limit.
#
# Endpoint: https://www.ebi.ac.uk/QuickGO/services

QUICKGO_URL <- "https://www.ebi.ac.uk/QuickGO/services"
QUICKGO_WEB <- "https://www.ebi.ac.uk/QuickGO/term"

# The most annotation lines QuickGO sends per page.
QUICKGO_PAGE_MAX <- 200L

# The three GO aspects. biological_process is the default because it is the axis
# that says what a gene does, not where it is or what it binds.
QUICKGO_ASPECTS <- c(
  "biological_process",
  "molecular_function",
  "cellular_component"
)

# The GO evidence codes that come from an experiment, the high-throughput
# codes included. They are listed first in `evidence`.
QUICKGO_EXPERIMENTAL <- c(
  "EXP",
  "IDA",
  "IPI",
  "IMP",
  "IGI",
  "IEP",
  "HTP",
  "HDA",
  "HMP",
  "HGI",
  "HEP"
)

# The distinct values of `x`, joined into one string. NA when there are none.
quickgo_join <- function(x) {
  x <- unique(x[!is.na(x) & nzchar(x)])
  if (length(x) == 0) NA_character_ else paste(x, collapse = "; ")
}

#' Turn a QuickGO annotation response into a table
#'
#' Needs no network.
#'
#' @section NOT annotations:
#' QuickGO marks a line with a qualifier such as `NOT|involved_in` when the
#' evidence shows the gene product does not have the function. A term whose
#' lines are all NOT lines keeps its row, with `negated = TRUE`. Filter on
#' `negated` before counting or listing what a gene product does.
#'
#' A term with both kinds of line is a positive row: `negated` is `FALSE`,
#' `evidence` and `reference` come from the positive lines, and `qualifier`
#' lists the NOT qualifier too.
#'
#' @section Several lines for one term:
#' `evidence` holds the distinct evidence codes of the term's lines, joined
#' with `"; "`, with the experimental codes (`EXP`, `IDA`, `IPI`, `IMP`,
#' `IGI`, `IEP` and the high-throughput codes) first. `reference` holds the
#' distinct references of the same lines, in the same order. A term with one
#' line has one code and one reference.
#'
#' @param body A parsed QuickGO `annotation/search` response.
#'
#' @return A tibble of `go_id`, `go_name`, `evidence`, `reference`, `aspect`,
#'   `source_url`, `qualifier`, and `negated`, one row per distinct GO term.
#'   `qualifier` is the relation between the gene product and the term, for
#'   example `involved_in`, and `negated` is `TRUE` when every line of the
#'   term is a NOT line. `NULL` when there are no terms.
#'
#' @inherit quickgo_annotations references
#'
#' @examples
#' body <- list(results = list(list(
#'   goId = "GO:0001937",
#'   goName = "negative regulation of endothelial cell proliferation",
#'   goEvidence = "IMP",
#'   reference = "PMID:16648142"
#' )))
#' quickgo_parse_annotations(body)
#'
#' @export
quickgo_parse_annotations <- function(body) {
  records <- biohttp::pluck_at(body, "results")
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  go_id <- col_chr(records, "goId")
  # A row whose goId is not a GO id is not an annotation, so it is dropped.
  is_go <- !is.na(go_id) & grepl("^GO:", go_id)
  if (!any(is_go)) {
    return(NULL)
  }
  records <- records[is_go]
  go_id <- go_id[is_go]
  qualifier <- col_chr(records, "qualifier")
  evidence <- col_chr(records, "goEvidence")
  reference <- col_chr(records, "reference")
  is_not <- !is.na(qualifier) & grepl("^NOT", qualifier)
  experimental <- evidence %in% QUICKGO_EXPERIMENTAL

  first <- !duplicated(go_id)
  terms <- go_id[first]
  lines_of <- split(seq_along(go_id), factor(go_id, levels = terms))
  negated <- vapply(lines_of, function(at) all(is_not[at]), logical(1))
  # The lines that speak for the row: the positive lines, or every line when
  # the term has NOT lines only. Experimental lines go first.
  speaking <- lapply(lines_of, function(at) {
    if (!all(is_not[at])) {
      at <- at[!is_not[at]]
    }
    at[order(!experimental[at])]
  })
  join_over <- function(lines, values) {
    vapply(lines, function(at) quickgo_join(values[at]), character(1))
  }
  tibble::tibble(
    go_id = terms,
    go_name = trimws(col_chr(records, "goName")[first]),
    evidence = unname(join_over(speaking, evidence)),
    reference = unname(join_over(speaking, reference)),
    aspect = col_chr(records, "goAspect")[first],
    source_url = paste0(QUICKGO_WEB, "/", terms),
    # Positive qualifiers first, so a NOT qualifier never leads a positive row.
    qualifier = unname(join_over(
      lapply(lines_of, function(at) at[order(is_not[at])]),
      qualifier
    )),
    negated = unname(negated)
  )
}

#' GO annotations for a UniProt accession
#'
#' QuickGO sends its annotation lines in pages of at most 200. Every page is
#' read, up to `max_pages`, and the lines from all pages are collapsed to one
#' row per term. A term the gene product is annotated as not having is in the
#' table too, with `negated = TRUE`. Pages left unread after `max_pages` do
#' not fail the call: the result stays `ok`, and `detail` gives the number of
#' lines read and the number QuickGO holds. A page after the first that fails
#' makes the whole call fail, with that page's envelope.
#'
#' @param accession A UniProt accession, for example `"P21359"`.
#' @param aspect One of `"biological_process"`, `"molecular_function"`, or
#'   `"cellular_component"`.
#' @param limit Annotation lines per page, from 1 to 200, QuickGO's maximum.
#'   A line is one piece of evidence, and one term can have several.
#' @param max_pages The most pages to read, which caps the number of requests.
#' @param ... Passed to [biohttp::get_json()] and [biohttp::get_json_many()],
#'   for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [quickgo_parse_annotations()].
#'
#' @references
#' Binns et al. (2009). QuickGO: a web-based tool for Gene Ontology
#' searching. Bioinformatics 25(22), 3045-3046.
#' \doi{10.1093/bioinformatics/btp536}
#'
#' Service documentation: <https://www.ebi.ac.uk/QuickGO/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(quickgo_annotations("P21359"))
#' }
#'
#' @export
quickgo_annotations <- function(
  accession,
  aspect = c(
    "biological_process",
    "molecular_function",
    "cellular_component"
  ),
  limit = QUICKGO_PAGE_MAX,
  max_pages = 10,
  ...
) {
  aspect <- match.arg(aspect)
  if (
    length(limit) != 1 ||
      is.na(limit) ||
      limit < 1 ||
      limit > QUICKGO_PAGE_MAX
  ) {
    stop(
      "limit has to be between 1 and ",
      QUICKGO_PAGE_MAX,
      ", the most lines QuickGO sends per page",
      call. = FALSE
    )
  }
  if (length(max_pages) != 1 || is.na(max_pages) || max_pages < 1) {
    stop("max_pages has to be 1 or more", call. = FALSE)
  }
  cleaned <- clean_accession(accession)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "QuickGO",
      detail = "no usable UniProt accession was supplied"
    ))
  }
  query_for <- function(page) {
    list(
      geneProductId = paste0("UniProtKB:", cleaned),
      aspect = aspect,
      # Without this QuickGO sends ids and no labels.
      includeFields = "goName",
      limit = as.integer(limit),
      page = as.integer(page)
    )
  }
  res <- biohttp::get_json(
    QUICKGO_URL,
    path = "annotation/search",
    query = query_for(1L),
    source = "QuickGO",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  # pageInfo$total is the number of pages. The first page says how many there
  # are, and the rest are fetched together.
  pages <- num_at(biohttp::pluck_at(res$data, "pageInfo"), "total")
  pages <- if (is.na(pages)) 1L else as.integer(pages)
  last <- as.integer(min(pages, max_pages))
  bodies <- list(res$data)
  if (last > 1L) {
    rest <- biohttp::get_json_many(
      QUICKGO_URL,
      path = "annotation/search",
      queries = lapply(seq(2L, last), query_for),
      source = "QuickGO",
      ...
    )
    failed <- Filter(function(page) !isTRUE(page$ok), rest)
    if (length(failed) > 0) {
      return(failed[[1]])
    }
    bodies <- c(bodies, lapply(rest, function(page) page$data))
  }
  records <- unlist(
    lapply(bodies, function(body) biohttp::pluck_at(body, "results")),
    recursive = FALSE,
    use.names = FALSE
  )
  parsed <- quickgo_parse_annotations(list(results = records))
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "QuickGO",
      http = res$http,
      detail = paste0("QuickGO has no ", aspect, " annotations for ", cleaned)
    ))
  }
  # Pages left unread after max_pages do not fail the call. `detail` gives how
  # many lines were read and how many QuickGO holds.
  detail <- NULL
  if (pages > last) {
    hits <- num_at(res$data, "numberOfHits")
    detail <- paste0(
      "read ",
      length(records),
      if (is.na(hits)) "" else paste0(" of ", hits),
      " annotation lines, because max_pages = ",
      max_pages,
      " stopped the paging. Raise max_pages to read the rest."
    )
  }
  biohttp::envelope(
    "ok",
    data = parsed,
    source = "QuickGO",
    http = res$http,
    detail = detail
  )
}
