# g:Profiler g:GOSt: functional enrichment of a gene list.
#
# One POST to /api/gost/profile/ with the whole list. g:Profiler maps each
# input to an Ensembl gene, tests the list against each chosen source and
# returns the terms sorted by corrected p-value, smallest first. The help of
# gprofiler_parse_enrich() describes the inputs it cannot use.
#
# A versioned Ensembl id such as ENSG00000157764.14 fails to map, so the
# version is dropped before sending. An input made of digits is read as an
# Entrez gene id, and R writes 100000 as "1e+05", so a number is written out
# in full.
#
# httr2 writes a vector of length one as a bare JSON string, and g:Profiler
# answers 400 to `sources` sent that way ("No legal source provided"). So
# `query` and `sources` always go as arrays. `background` is the exception:
# one string is read as a namespace such as AFFY_HG_U133A, or as genes split
# on white space, while ["AFFY_HG_U133A"] is read as one gene and fails with
# 400. A background of one value goes as a string and a longer one as an
# array, as gprofiler2 does.
#
# A source g:Profiler does not know, or does not hold for the organism, is
# missing from meta.query_metadata.sources, and the call still answers 200.
# gprofiler_untested() compares that list with the sources asked for.
#
# With evidence codes on, the `intersections` of a term has one entry per
# gene of meta.genes_metadata.query.<name>.ensgs, in that order, and an empty
# entry means the gene is not in the term. `mapping` turns the genes back
# into the identifiers that were sent.
#
# g:Profiler explains a 400 in a JSON `message` that biohttp does not keep,
# so the client checks what it can before sending and lists the known causes
# in the detail of a 400.
#
# Endpoint: https://biit.cs.ut.ee/gprofiler/api/gost/profile/

GPROFILER_URL <- "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
GPROFILER_SOURCE <- "g:Profiler"
GPROFILER_KEGG_WEB <- "https://www.kegg.jp/pathway/map"
GPROFILER_WP_WEB <- "https://www.wikipathways.org/pathways"

# The correction methods and domain scopes the API documents. Anything else is
# refused before sending, because g:Profiler answers an unknown correction
# method with HTTP 500.
GPROFILER_CORRECTIONS <- c("g_SCS", "fdr", "bonferroni")
GPROFILER_SCOPES <- c("annotated", "known", "custom", "custom_annotated")

# How many identifiers `detail` names before it points at the attribute.
GPROFILER_DETAIL_MAX <- 20L

# An Ensembl gene, transcript or protein id with its version, for any species:
# ENSG00000157764.14, ENSMUSG00000017167.15, ENST00000288602.11.
GPROFILER_ENSEMBL_VERSION <- "^(ENS[A-Z]*[GTP][0-9]{11})\\.[0-9]+$"

# Identifiers ready to send: numbers written out in full, trimmed, blanks
# dropped, and the version taken off an Ensembl gene, transcript or protein
# id. A number has to be whole, because it is read as an Entrez id. `arg`
# names the argument in the error.
gprofiler_ids <- function(x, arg = "genes") {
  if (is.null(x) || length(x) == 0) {
    return(character())
  }
  if (is.factor(x)) {
    x <- as.character(x)
  }
  out <- if (is.numeric(x)) {
    # format() keeps 7 significant digits and would send 12345678.5 as the
    # Entrez id 12345679, so a fraction is refused first.
    partial <- !is.na(x) & (!is.finite(x) | x != round(x))
    if (any(partial)) {
      stop(
        "`",
        arg,
        "` holds numbers that are not whole: ",
        gprofiler_name_list(as.character(x[partial])),
        ". A number is read as an Entrez gene id, which is a whole number.",
        call. = FALSE
      )
    }
    vapply(
      x,
      function(v) {
        if (is.na(v)) NA_character_ else formatC(v, format = "f", digits = 0)
      },
      character(1),
      USE.NAMES = FALSE
    )
  } else {
    as.character(x)
  }
  out <- trimws(out)
  out <- out[!is.na(out) & nzchar(out)]
  sub(GPROFILER_ENSEMBL_VERSION, "\\1", out, ignore.case = TRUE)
}

# Stop unless a switch is a single TRUE or FALSE.
gprofiler_check_flag <- function(value, name) {
  if (!isTRUE(value) && !isFALSE(value)) {
    stop("`", name, "` has to be TRUE or FALSE.", call. = FALSE)
  }
  invisible(value)
}

# A link to the term at its source, or NA. Vectorised over the rows.
gprofiler_term_url <- function(source, term_id) {
  url <- rep(NA_character_, length(term_id))
  # The artificial roots: KEGG:00000, REAC:0000000, WP:000000 and the like.
  root <- is.na(term_id) | grepl("^[A-Z]+:0+$", term_id)
  bare <- sub("^[A-Z]+:", "", term_id)
  go <- !root & grepl("^GO:", source)
  url[go] <- paste0(QUICKGO_WEB, "/", term_id[go])
  reac <- !root & source %in% "REAC"
  url[reac] <- paste0(REACTOME_WEB, "/", bare[reac])
  kegg <- !root & source %in% "KEGG"
  url[kegg] <- paste0(GPROFILER_KEGG_WEB, bare[kegg])
  wp <- !root & source %in% "WP"
  url[wp] <- paste0(GPROFILER_WP_WEB, "/", bare[wp])
  hp <- !root & source %in% "HP"
  url[hp] <- paste0(HPO_TERM_WEB, "/", term_id[hp])
  url
}

# The genes of each term, as the identifiers that were sent, joined by commas.
# NA for every row when the body carries no intersections, which is what a
# request without evidence codes gets.
gprofiler_intersections <- function(records, body) {
  lookups <- list()
  lookup_for <- function(name) {
    if (is.null(lookups[[name]])) {
      query <- biohttp::pluck_at(body, "meta", "genes_metadata", "query", name)
      ensgs <- as.character(unlist(biohttp::pluck_at(query, "ensgs")))
      mapping <- biohttp::pluck_at(query, "mapping", default = list())
      from <- as.character(rep(names(mapping), lengths(mapping)))
      to <- as.character(unlist(mapping, use.names = FALSE))
      # An Ensembl id with no input behind it keeps its own id.
      inputs <- from[match(ensgs, to)]
      inputs[is.na(inputs)] <- ensgs[is.na(inputs)]
      lookups[[name]] <<- list(inputs = inputs)
    }
    lookups[[name]]
  }
  vapply(
    records,
    function(rec) {
      hits <- biohttp::pluck_at(rec, "intersections")
      if (is.null(hits)) {
        return(NA_character_)
      }
      name <- as.character(biohttp::pluck_at(rec, "query", default = "query_1"))
      inputs <- lookup_for(name)$inputs
      # The entries line up with ensgs by position. If the counts differ the
      # alignment is lost, and NA is safer than naming the wrong genes.
      if (length(hits) != length(inputs)) {
        return(NA_character_)
      }
      in_term <- lengths(hits) > 0
      paste(unique(inputs[in_term]), collapse = ",")
    },
    character(1)
  )
}

# One row per input that was sent, in the order sent, with what g:Profiler did
# with it. The help of gprofiler_parse_enrich() lists the four outcomes.
gprofiler_inputs <- function(body, name = "query_1") {
  sent <- as.character(unlist(
    biohttp::pluck_at(body, "meta", "query_metadata", "queries", name)
  ))
  genes <- biohttp::pluck_at(body, "meta", "genes_metadata")
  failed <- as.character(unlist(biohttp::pluck_at(genes, "failed")))
  ambiguous <- biohttp::pluck_at(genes, "ambiguous", default = list())
  duplicates <- as.character(unlist(biohttp::pluck_at(genes, "duplicates")))
  mapping <- biohttp::pluck_at(
    genes,
    "query",
    name,
    "mapping",
    default = list()
  )

  status <- rep(NA_character_, length(sent))
  ensembl <- rep(NA_character_, length(sent))
  used <- character()
  for (i in seq_along(sent)) {
    x <- sent[[i]]
    if (x %in% failed) {
      status[i] <- "not_found"
    } else if (x %in% names(ambiguous)) {
      status[i] <- "ambiguous"
      ensembl[i] <- paste(col_chr(ambiguous[[x]], "gene_id"), collapse = ";")
    } else if (x %in% names(mapping) && !(x %in% used)) {
      status[i] <- "mapped"
      ensembl[i] <- paste(unlist(mapping[[x]]), collapse = ";")
      used <- c(used, x)
    } else if (x %in% duplicates || x %in% used) {
      status[i] <- "duplicate"
    }
  }
  tibble::tibble(input = sent, status = status, ensembl_gene = ensembl)
}

# The sources asked for that g:Profiler did not test. "GO" counts as tested
# when any GO branch was.
gprofiler_untested <- function(asked, tested) {
  asked <- unique(asked)
  if (length(asked) == 0) {
    return(character())
  }
  covered <- vapply(
    asked,
    function(s) s %in% tested || any(startsWith(tested, paste0(s, ":"))),
    logical(1)
  )
  asked[!covered]
}

# Name at most GPROFILER_DETAIL_MAX identifiers, then say how many more.
gprofiler_name_list <- function(x) {
  if (length(x) <= GPROFILER_DETAIL_MAX) {
    return(paste(x, collapse = ", "))
  }
  paste0(
    paste(x[seq_len(GPROFILER_DETAIL_MAX)], collapse = ", "),
    " and ",
    length(x) - GPROFILER_DETAIL_MAX,
    " more"
  )
}

# The sentence for `detail`: the data version, then every input or source that
# did not take part in the test.
gprofiler_detail <- function(body, inputs, asked_sources) {
  version <- as.character(
    biohttp::pluck_at(body, "meta", "version", default = NA_character_)
  )[1]
  parts <- if (is.na(version)) {
    character()
  } else {
    paste0("g:Profiler data version ", version, ".")
  }
  describe <- function(status, label) {
    hit <- inputs$input[inputs$status %in% status]
    if (length(hit) == 0) {
      return(character())
    }
    paste0(label, ": ", gprofiler_name_list(hit), ".")
  }
  parts <- c(
    parts,
    describe("not_found", "Not found, so left out of the test"),
    describe(
      "ambiguous",
      "Matched several Ensembl genes, so left out of the test"
    ),
    describe(
      "duplicate",
      "Counted once with an earlier input for the same gene"
    )
  )
  tested <- as.character(unlist(
    biohttp::pluck_at(body, "meta", "query_metadata", "sources")
  ))
  untested <- gprofiler_untested(asked_sources, tested)
  if (length(untested) > 0) {
    parts <- c(
      parts,
      paste0(
        "Sources asked for but not tested: ",
        paste(untested, collapse = ", "),
        "."
      )
    )
  }
  if (length(parts) == 0) NULL else paste(parts, collapse = " ")
}

#' Turn a g:Profiler g:GOSt response into a term table
#'
#' Needs no network. One row per term, in the order g:Profiler sent them, which
#' is by corrected p-value, smallest first.
#'
#' @section Inputs left out of the test:
#' g:Profiler answers even when it cannot use some of the inputs. The table
#' carries an `inputs` attribute, read with `attr(x, "inputs")`, that has one
#' row per input sent, in the order sent, with `input`, `status` and
#' `ensembl_gene`. `status` is `"mapped"`; `"not_found"` for an input that
#' maps to no gene; `"ambiguous"` for an input that maps to several Ensembl
#' genes, listed in `ensembl_gene` separated by `;`; or `"duplicate"` for an
#' input that maps to a gene an earlier input already brought in. Inputs that
#' are not found or ambiguous are left out of the test. A duplicate is tested
#' once.
#'
#' @param body A parsed g:GOSt `profile` response for a single query, the whole
#'   body with `result` and `meta`.
#'
#' @return A tibble with one row per term: `source` (for example `"GO:BP"`,
#'   `"REAC"`, `"KEGG"` or `"WP"`), `term_id`, `term_name`, `p_adjusted` (the
#'   hypergeometric p-value after correction for multiple testing),
#'   `significant`, `term_size`, `query_size`, `intersection_size`,
#'   `effective_domain_size`, `precision` (`intersection_size / query_size`),
#'   `recall` (`intersection_size / term_size`), `intersection` (the input
#'   identifiers in the term, separated by commas, or `NA` when the response
#'   has no intersections), `source_url` (`NA` for a source with no term page
#'   and for the artificial root terms), and `data_version`, the g:Profiler
#'   release that answered, such as `"e114_eg62_p19_9dc92ac8"`. `query_size`
#'   can be smaller than the number of mapped inputs, because by default each
#'   source tests only the inputs it annotates. `NULL` when the response has no
#'   terms.
#'
#' @inherit gprofiler_enrich references
#'
#' @examples
#' body <- list(
#'   result = list(list(
#'     source = "KEGG", native = "KEGG:05211", name = "Renal cell carcinoma",
#'     p_value = 6.68e-13, significant = TRUE, term_size = 69,
#'     query_size = 8, intersection_size = 7, effective_domain_size = 8716,
#'     precision = 0.875, recall = 0.101, query = "query_1"
#'   )),
#'   meta = list(version = "e114_eg62_p19_9dc92ac8")
#' )
#' gprofiler_parse_enrich(body)
#'
#' @export
gprofiler_parse_enrich <- function(body) {
  records <- biohttp::pluck_at(body, "result")
  if (is.null(records) || !is.list(records) || length(records) == 0) {
    return(NULL)
  }
  term_id <- col_chr(records, "native")
  keep <- !is.na(term_id) & nzchar(term_id)
  if (!any(keep)) {
    return(NULL)
  }
  # Subset once, outside tibble(). Inside it, `term_id` names the column just
  # built, so term_id[keep] there would subset the kept ids a second time.
  records <- records[keep]
  kept <- term_id[keep]
  source <- col_chr(records, "source")
  version <- as.character(
    biohttp::pluck_at(body, "meta", "version", default = NA_character_)
  )[1]
  out <- tibble::tibble(
    source = source,
    term_id = kept,
    term_name = trimws(col_chr(records, "name")),
    p_adjusted = col_num(records, "p_value"),
    significant = vapply(
      records,
      function(rec) {
        value <- biohttp::pluck_at(rec, "significant", default = NA)
        if (is.logical(value) && length(value) == 1) value else NA
      },
      logical(1)
    ),
    term_size = as.integer(col_num(records, "term_size")),
    query_size = as.integer(col_num(records, "query_size")),
    intersection_size = as.integer(col_num(records, "intersection_size")),
    effective_domain_size = as.integer(
      col_num(records, "effective_domain_size")
    ),
    precision = col_num(records, "precision"),
    recall = col_num(records, "recall"),
    intersection = gprofiler_intersections(records, body),
    source_url = gprofiler_term_url(source, kept),
    data_version = rep(version, length(kept))
  )
  attr(out, "inputs") <- gprofiler_inputs(body)
  out
}

#' Functional enrichment of a gene list with g:Profiler
#'
#' Tests a gene list against GO terms, pathways (Reactome, KEGG and
#' WikiPathways) and the other term sets g:Profiler holds, in one request, and
#' returns the terms that are over-represented.
#'
#' @section Inputs left out of the test:
#' An input g:Profiler cannot map, or that maps to several Ensembl genes, is
#' left out without an error. The envelope's `detail` names those inputs, any
#' that were counted once with an earlier input for the same gene, and any
#' source in `sources` that was not tested. The table's `inputs` attribute has
#' the full account, as described in [gprofiler_parse_enrich()]. To keep an
#' ambiguous gene, send its Ensembl gene id.
#'
#' @section Reproducibility:
#' g:Profiler updates its data at least twice a year, and each update can
#' change the result. Every row carries `data_version`, the release that
#' answered, and `detail` starts with it. Report it with the result, as the
#' terms of service ask.
#'
#' @section Terms of use:
#' The g:Profiler terms of service (version 1.0, October 2026) allow free use,
#' academic and commercial, with no account. They ask callers to keep personal
#' data out of gene lists (no names, patient or sample codes), to send large
#' jobs as a few batched requests and not thousands of parallel ones, and to
#' cite g:Profiler and name the data sources and version used. The data
#' sources keep their own terms, and some restrict commercial reuse or
#' redistribution, so check the source's licence before reusing results
#' commercially. See <https://biit.cs.ut.ee/gprofiler/page/terms-of-service>.
#' The API documents no rate limit, so no throttle is set by default.
#'
#' @param genes A vector of gene identifiers: symbols, Ensembl gene ids, or
#'   Entrez gene ids, mixed if need be. Blanks are dropped, and an Ensembl
#'   gene, transcript or protein id of any species loses its version. A number
#'   is read as an Entrez id and has to be whole. Duplicates are sent, and
#'   g:Profiler counts each gene once.
#' @param organism A g:Profiler organism id, such as `"hsapiens"` or
#'   `"mmusculus"`. Case sensitive.
#' @param sources The term sets to test, such as `"GO:BP"`, `"GO:MF"`,
#'   `"GO:CC"`, `"GO"` (all three), `"KEGG"`, `"REAC"`, `"WP"`, `"TF"`,
#'   `"MIRNA"`, `"HPA"`, `"CORUM"` or `"HP"`. Case sensitive. `NULL`, the
#'   default, tests every source g:Profiler has for the organism.
#' @param threshold The significance threshold for the corrected p-value,
#'   above 0 and at most 1.
#' @param correction The multiple-testing correction: `"g_SCS"` (g:Profiler's
#'   own, the default), `"fdr"` (Benjamini-Hochberg) or `"bonferroni"`.
#' @param background Optional custom background: a vector of gene identifiers,
#'   or one string naming a namespace such as the array platform
#'   `"AFFY_HG_U133A"`. A single value is sent as a string, which g:Profiler
#'   reads as a namespace name or as genes separated by white space.
#' @param domain_scope The statistical domain: `"annotated"` (genes with at
#'   least one annotation in the source), `"known"` (all known genes),
#'   `"custom"` or `"custom_annotated"` (the background, or the annotated part
#'   of it). Defaults to `"annotated"`, or `"custom"` when `background` is
#'   given. The custom scopes need a `background`, and a `background` needs a
#'   custom scope.
#' @param significant_only `TRUE` (the default) for the significant terms
#'   only. `FALSE` returns every term tested, with `significant` set, and adds
#'   an artificial root term per source.
#' @param intersection `TRUE` to fill the `intersection` column with the genes
#'   in each term. It asks g:Profiler for evidence codes, which makes a large
#'   request slower and its response larger.
#' @param timeout Seconds to wait for the answer. A list of thousands of genes
#'   can take more than biohttp's default of 20.
#' @param ... Passed to [biohttp::post_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [gprofiler_parse_enrich()], with its `inputs` attribute, and whose
#'   `detail` gives the data version and the inputs and sources left out.
#'   `no_data` when no term passes the threshold or no input maps to a gene.
#'
#' @references
#' Kolberg et al. (2023). g:Profiler-interoperable web service for functional
#' enrichment analysis and gene identifier mapping (2023 update). Nucleic Acids
#' Research 51(W1), W207-W212. \doi{10.1093/nar/gkad347}
#'
#' Service documentation: <https://biit.cs.ut.ee/gprofiler/page/apis>
#'
#' @examples
#' \donttest{
#' res <- gprofiler_enrich(
#'   c("NF1", "BRAF", "KRAS", "HRAS", "PTPN11"),
#'   sources = c("GO:BP", "REAC", "KEGG")
#' )
#' biohttp::body_or_null(res)
#' }
#'
#' @export
gprofiler_enrich <- function(
  genes,
  organism = "hsapiens",
  sources = NULL,
  threshold = 0.05,
  correction = "g_SCS",
  background = NULL,
  domain_scope = if (is.null(background)) "annotated" else "custom",
  significant_only = TRUE,
  intersection = FALSE,
  timeout = 60,
  ...
) {
  if (is.list(genes) || is.list(background)) {
    stop(
      "`genes` and `background` take a vector of identifiers, not a list ",
      "or a data frame.",
      call. = FALSE
    )
  }
  check_one_value(
    organism,
    quote(organism),
    "organism",
    "Call this once per organism."
  )
  if (
    !is.character(organism) ||
      length(organism) != 1L ||
      !grepl("^[A-Za-z0-9_]+$", organism)
  ) {
    stop(
      "`organism` has to be a g:Profiler organism id, such as \"hsapiens\".",
      call. = FALSE
    )
  }
  if (
    !is.numeric(threshold) ||
      length(threshold) != 1L ||
      is.na(threshold) ||
      threshold <= 0 ||
      threshold > 1
  ) {
    stop(
      "`threshold` has to be one number above 0 and at most 1.",
      call. = FALSE
    )
  }
  if (length(correction) != 1L || !correction %in% GPROFILER_CORRECTIONS) {
    stop(
      "`correction` has to be one of ",
      paste0("\"", GPROFILER_CORRECTIONS, "\"", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  if (length(domain_scope) != 1L || !domain_scope %in% GPROFILER_SCOPES) {
    stop(
      "`domain_scope` has to be one of ",
      paste0("\"", GPROFILER_SCOPES, "\"", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  gprofiler_check_flag(significant_only, "significant_only")
  gprofiler_check_flag(intersection, "intersection")
  custom <- domain_scope %in% c("custom", "custom_annotated")
  bg <- gprofiler_ids(background, "background")
  if (custom && length(bg) == 0) {
    stop(
      "`domain_scope = \"",
      domain_scope,
      "\"` needs a `background` with at least one identifier.",
      call. = FALSE
    )
  }
  if (!custom && !is.null(background)) {
    stop(
      "A `background` needs `domain_scope = \"custom\"` or ",
      "\"custom_annotated\"; it was \"",
      domain_scope,
      "\".",
      call. = FALSE
    )
  }
  asked <- trimws(as.character(sources %||% character()))
  asked <- asked[!is.na(asked) & nzchar(asked)]

  ids <- gprofiler_ids(genes)
  if (length(ids) == 0) {
    return(biohttp::status_no_data(
      source = GPROFILER_SOURCE,
      detail = "no usable gene identifiers were supplied"
    ))
  }

  body <- list(
    organism = organism,
    # as.list() keeps a list of one an array. See the header.
    query = as.list(ids),
    sources = as.list(asked),
    user_threshold = threshold,
    significance_threshold_method = correction,
    domain_scope = domain_scope,
    all_results = !significant_only,
    no_evidences = !intersection,
    output = "json"
  )
  if (custom) {
    # One value goes as a string, so it can name a namespace. See the header.
    body$background <- if (length(bg) == 1L) bg else as.list(bg)
  }
  res <- biohttp::post_json(
    GPROFILER_URL,
    body = body,
    source = GPROFILER_SOURCE,
    timeout = timeout,
    ...
  )
  if (!isTRUE(res$ok)) {
    if (identical(res$http, 400L)) {
      res$detail <- paste0(
        res$detail %||% "g:Profiler returned HTTP 400",
        ". g:Profiler answers 400 for an unknown organism id, when none of ",
        "the sources is known, or for a background it cannot read."
      )
    }
    return(res)
  }
  inputs <- gprofiler_inputs(res$data)
  detail <- gprofiler_detail(res$data, inputs, asked)
  parsed <- gprofiler_parse_enrich(res$data)
  if (is.null(parsed)) {
    mapped <- sum(inputs$status %in% c("mapped", "duplicate"))
    reason <- if (nrow(inputs) > 0 && mapped == 0) {
      "g:Profiler mapped none of the inputs to a single gene."
    } else {
      "g:Profiler found no term that passes the threshold."
    }
    return(biohttp::status_no_data(
      source = GPROFILER_SOURCE,
      http = res$http,
      detail = paste(c(reason, detail), collapse = " ")
    ))
  }
  biohttp::envelope(
    "ok",
    data = parsed,
    source = GPROFILER_SOURCE,
    http = res$http,
    detail = detail
  )
}
