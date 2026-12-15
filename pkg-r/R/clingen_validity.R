# ClinGen gene-disease validity: how strong the curated evidence is that a gene
# causes a disease.
#
# This service is separate from the Allele Registry in clingen.R and runs on a
# different host, so biohttp gives each its own breaker.
#
# ClinGen has no per-gene API. It publishes one public CC0 bulk CSV, so the
# client fetches the whole file and the caller filters it. biohttp caches on the
# URL, so the download happens once per process and later lookups are served
# from memory.
#
# The header is not the first row. The file opens with a three-line banner, a
# row of "++++" separators, the real header, another row of "++++", and only
# then the data. An ordinary CSV read gives a table whose column names are
# "CLINGEN GENE DISEASE VALIDITY CURATIONS" and whose first two data rows are
# plus signs. So the parser looks for the header and drops the separator rows.
#
# Endpoint: https://search.clinicalgenome.org/kb/gene-validity/download

CLINGEN_VALIDITY_URL <- "https://search.clinicalgenome.org"
CLINGEN_VALIDITY_PATH <- "kb/gene-validity/download"

# The marker that finds the real header row.
CLINGEN_HEADER_MARKER <- "\"GENE SYMBOL\""

#' Parse the ClinGen gene-validity CSV
#'
#' Needs no network. Takes the file as a single string, the way
#' [biohttp::get_text()] returns it.
#'
#' @param text The CSV file contents.
#'
#' @return A tibble of `gene`, `hgnc`, `disease`, `mondo`, `moi`,
#'   `classification`, `sop`, `panel`, `date`, and `source_url`, one row per
#'   curation. A gene appears once per disease it has been curated against.
#'   `NULL` when the file is empty or carries no header.
#'
#' @inherit clingen_gene_validity references
#'
#' @examples
#' text <- paste(
#'   '"CLINGEN GENE DISEASE VALIDITY CURATIONS","",""',
#'   '"+++","+++","+++"',
#'   '"GENE SYMBOL","DISEASE LABEL","CLASSIFICATION"',
#'   '"+++","+++","+++"',
#'   '"NF1","neurofibromatosis type 1","Definitive"',
#'   sep = "\n"
#' )
#' clingen_parse_validity(text)
#'
#' @export
clingen_parse_validity <- function(text) {
  if (is.null(text) || length(text) != 1 || !nzchar(text)) {
    return(NULL)
  }
  lines <- strsplit(text, "\r?\n")[[1]]
  header <- which(grepl(CLINGEN_HEADER_MARKER, lines, fixed = TRUE))
  if (length(header) == 0) {
    return(NULL)
  }
  body <- lines[header[1]:length(lines)]
  # Drop the separator rows and any blank line. A row of plus signs would
  # otherwise arrive as a curation.
  body <- body[!grepl("^\"\\++\"", body) & nzchar(trimws(body))]
  if (length(body) <= 1) {
    return(NULL)
  }
  frame <- tryCatch(
    utils::read.csv(
      text = paste(body, collapse = "\n"),
      check.names = FALSE,
      colClasses = "character"
    ),
    error = function(e) NULL
  )
  if (is.null(frame) || nrow(frame) == 0) {
    return(NULL)
  }
  column <- function(name) {
    if (name %in% names(frame)) {
      as.character(frame[[name]])
    } else {
      rep(NA_character_, nrow(frame))
    }
  }
  tibble::tibble(
    gene = column("GENE SYMBOL"),
    hgnc = column("GENE ID (HGNC)"),
    disease = column("DISEASE LABEL"),
    mondo = column("DISEASE ID (MONDO)"),
    moi = column("MOI"),
    classification = column("CLASSIFICATION"),
    sop = column("SOP"),
    panel = column("GCEP"),
    date = column("CLASSIFICATION DATE"),
    source_url = column("ONLINE REPORT")
  )
}

#' Filter a parsed validity table to one or more genes
#'
#' Needs no network. Matching is case-insensitive on the symbol.
#'
#' @param table A tibble from [clingen_parse_validity()].
#' @param symbols Gene symbols.
#'
#' @return The matching rows, or `NULL` when none match.
#'
#' @inherit clingen_gene_validity references
#'
#' @examples
#' table <- tibble::tibble(
#'   gene = c("NF1", "TP53"),
#'   classification = c("Definitive", "Definitive")
#' )
#' clingen_validity_for(table, "nf1")
#'
#' @export
clingen_validity_for <- function(table, symbols) {
  if (is.null(table) || nrow(table) == 0) {
    return(NULL)
  }
  wanted <- toupper(trimws(as.character(symbols)))
  wanted <- wanted[!is.na(wanted) & nzchar(wanted)]
  if (length(wanted) == 0) {
    return(NULL)
  }
  hit <- toupper(table$gene) %in% wanted
  if (!any(hit)) {
    return(NULL)
  }
  table[hit, , drop = FALSE]
}

#' The ClinGen gene-disease validity table
#'
#' Fetches the whole published CSV. ClinGen has no per-gene endpoint, and the
#' download is cached, so it happens once per session. Use
#' [clingen_validity_for()] to narrow the result.
#'
#' @param ... Passed to [biohttp::get_text()], for example `timeout`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [clingen_parse_validity()].
#'
#' @references
#' Strande et al. (2017). Evaluating the clinical validity of gene-disease
#' associations: an evidence-based framework developed by the Clinical
#' Genome Resource. The American Journal of Human Genetics 100(6), 895-906.
#' \doi{10.1016/j.ajhg.2017.04.015}
#'
#' Service documentation: <https://search.clinicalgenome.org/>
#'
#' @examples
#' \donttest{
#' table <- biohttp::body_or_null(clingen_gene_validity())
#' clingen_validity_for(table, c("NF1", "TP53"))
#' }
#'
#' @export
clingen_gene_validity <- function(...) {
  res <- biohttp::get_text(
    CLINGEN_VALIDITY_URL,
    path = CLINGEN_VALIDITY_PATH,
    source = "ClinGen",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- clingen_parse_validity(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "ClinGen",
      http = res$http,
      detail = "the ClinGen validity file carried no curations"
    ))
  }
  biohttp::status_ok(data = parsed, source = "ClinGen", http = res$http)
}
