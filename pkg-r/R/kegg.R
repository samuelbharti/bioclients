# KEGG: the pathways a human gene is in, and the compounds in a pathway.
#
# KEGG offers this API for academic use by academic users only. The Licence
# section of each help page gives the terms.
#
# KEGG answers /link and /list with text/plain: one pair per line, two
# columns split by a tab, and no header row. So the client uses
# biohttp::get_text() and the parsers split lines.
#
# /link writes an id with its database prefix (`path:hsa04010`, `cpd:C00022`,
# `hsa:4763`) and /list writes it without (`hsa04010`, `C00022`). The parsers
# strip the prefix on both sides before they match names to ids.
#
# A gene KEGG does not know and a gene in no pathway both get a 200 whose
# body is one newline, so both are no_data. A wrong database name gets a 400
# with an empty body, which comes back as the failing envelope.
#
# /list answers 404 with an empty body when it knows none of the ids asked
# for, and 200 with the lines it has when it knows some of them. So a 404
# from a name lookup means no names, and the rows keep a name of NA.
#
# Endpoint: https://rest.kegg.jp

KEGG_URL <- "https://rest.kegg.jp"
KEGG_WEB <- "https://www.kegg.jp"

# The documented rate, 3 calls a second. It is the default, so a caller keeps
# to it without reading KEGG's page.
KEGG_THROTTLE <- list(capacity = 3, fill_time_s = 1)

# The most ids the manual allows in one /list call.
KEGG_LIST_MAX_IDS <- 10L

# The most /list chunks a compound lookup sends before it asks for the whole
# compound list instead.
KEGG_LIST_MAX_CHUNKS <- 5L

# What /list/pathway/hsa adds to the end of every human pathway name. Only
# this suffix is removed, because many names have " - " inside them, such as
# "Drug metabolism - cytochrome P450".
KEGG_HUMAN_SUFFIX <- " - Homo sapiens \\(human\\)$"

# Split a KEGG flat-text body into its two columns, or NULL when it has no
# usable line. A line with no tab is dropped.
kegg_read_pairs <- function(text) {
  if (is.null(text) || length(text) != 1 || is.na(text)) {
    return(NULL)
  }
  lines <- strsplit(as.character(text), "\r?\n")[[1]]
  lines <- lines[nzchar(trimws(lines))]
  parts <- strsplit(lines, "\t", fixed = TRUE)
  parts <- parts[lengths(parts) >= 2]
  if (length(parts) == 0) {
    return(NULL)
  }
  list(
    first = trimws(vapply(parts, `[[`, character(1), 1L)),
    second = trimws(vapply(
      parts,
      function(p) paste(p[-1], collapse = "\t"),
      character(1)
    ))
  )
}

# Drop the database prefix KEGG writes in /link: "path:hsa04010" becomes
# "hsa04010", "cpd:C00022" becomes "C00022". Vectorised.
kegg_strip_prefix <- function(id) {
  sub("^[A-Za-z0-9_-]+:", "", id)
}

# Look up each id in a /list body. NA for an id the body does not name.
kegg_names_for <- function(ids, names) {
  pairs <- kegg_read_pairs(names)
  if (is.null(pairs)) {
    return(rep(NA_character_, length(ids)))
  }
  pairs$second[match(ids, kegg_strip_prefix(pairs$first))]
}

# An Entrez id as the digits KEGG takes, or NULL. A number is written out in
# full, because as.character(1e8) is "1e+08". Leading zeros are dropped,
# because KEGG knows hsa:4763 and has nothing for hsa:0004763.
kegg_clean_entrez <- function(entrez) {
  if (biohttp::is_blank(entrez)) {
    return(NULL)
  }
  if (is.numeric(entrez)) {
    if (entrez != round(entrez) || entrez < 1) {
      return(NULL)
    }
    id <- format(entrez, scientific = FALSE, trim = TRUE)
  } else {
    id <- trimws(as.character(entrez))
  }
  if (!grepl("^[0-9]+$", id)) {
    return(NULL)
  }
  id <- sub("^0+", "", id)
  if (nzchar(id)) id else NULL
}

# A pathway id as the reference map KEGG links compounds from, or NULL.
# "hsa00010", "path:hsa00010", "map00010" and "00010" all become "map00010".
kegg_clean_pathway <- function(pathway) {
  if (biohttp::is_blank(pathway)) {
    return(NULL)
  }
  id <- tolower(trimws(as.character(pathway)))
  parts <- regmatches(
    id,
    regexec("^(?:path:)?(?:[a-z]{2,4})?([0-9]{5})$", id, perl = TRUE)
  )[[1]]
  if (length(parts) != 2) NULL else paste0("map", parts[[2]])
}

#' Turn a KEGG gene-to-pathway link into a table
#'
#' Needs no network. Takes the bodies as single strings, the way
#' [biohttp::get_text()] returns them.
#'
#' @param links The body of `/link/pathway/hsa:<entrez>`: tab-separated lines
#'   such as `"hsa:4763\tpath:hsa04010"`.
#' @param names Optional. The body of `/list/pathway/hsa`: lines such as
#'   `"hsa04010\tMAPK signaling pathway - Homo sapiens (human)"`. `NULL` leaves
#'   every name `NA`.
#'
#' @return A tibble of `entrez`, `pathway_id`, `name`, and `source_url`, one row
#'   per pathway, in the order KEGG lists them. `name` has the trailing
#'   " - Homo sapiens (human)" removed, and is `NA` for a pathway `names` does
#'   not list. `NULL` when `links` has no pathway.
#'
#' @inheritSection kegg_gene_pathways Licence
#' @inherit kegg_gene_pathways references
#'
#' @examples
#' links <- "hsa:4763\tpath:hsa04010\nhsa:4763\tpath:hsa04014"
#' names <- paste(
#'   "hsa04010\tMAPK signaling pathway - Homo sapiens (human)",
#'   "hsa04014\tRas signaling pathway - Homo sapiens (human)",
#'   sep = "\n"
#' )
#' kegg_parse_pathways(links, names)
#'
#' @export
kegg_parse_pathways <- function(links, names = NULL) {
  pairs <- kegg_read_pairs(links)
  if (is.null(pairs)) {
    return(NULL)
  }
  pathway_id <- kegg_strip_prefix(pairs$second)
  keep <- nzchar(pathway_id)
  if (!any(keep)) {
    return(NULL)
  }
  kept <- pathway_id[keep]
  name <- sub(KEGG_HUMAN_SUFFIX, "", kegg_names_for(kept, names))
  tibble::tibble(
    entrez = sub("^hsa:", "", pairs$first[keep]),
    pathway_id = kept,
    name = name,
    source_url = paste0(KEGG_WEB, "/pathway/", kept)
  )
}

#' Turn a KEGG pathway-to-compound link into a table
#'
#' Needs no network. Takes the bodies as single strings, the way
#' [biohttp::get_text()] returns them.
#'
#' @param links The body of `/link/compound/<map>`: tab-separated lines such
#'   as `"path:map00010\tcpd:C00022"`.
#' @param names Optional. One `/list` body, or several pasted together with
#'   newlines: lines such as `"C00022\tPyruvate; Pyruvic acid"`. `NULL` leaves
#'   every name `NA`.
#'
#' @return A tibble of `pathway_id`, `compound_id`, `name`, `synonyms`, and
#'   `source_url`, one row per compound, in the order KEGG lists them. `name`
#'   is the first name KEGG gives, and `synonyms` the rest, separated by
#'   `"; "`, or `NA` when there is one name. Both are `NA` for a compound
#'   `names` does not list. `NULL` when `links` has no compound.
#'
#' @inheritSection kegg_gene_pathways Licence
#' @inherit kegg_gene_pathways references
#'
#' @examples
#' links <- "path:map00010\tcpd:C00022\npath:map00010\tcpd:C00267"
#' names <- paste(
#'   "C00022\tPyruvate; Pyruvic acid; 2-Oxopropanoate",
#'   "C00267\talpha-D-Glucose",
#'   sep = "\n"
#' )
#' kegg_parse_compounds(links, names)
#'
#' @export
kegg_parse_compounds <- function(links, names = NULL) {
  pairs <- kegg_read_pairs(links)
  if (is.null(pairs)) {
    return(NULL)
  }
  compound_id <- kegg_strip_prefix(pairs$second)
  keep <- nzchar(compound_id)
  if (!any(keep)) {
    return(NULL)
  }
  kept <- compound_id[keep]
  split_names <- strsplit(kegg_names_for(kept, names), "; ", fixed = TRUE)
  tibble::tibble(
    pathway_id = kegg_strip_prefix(pairs$first[keep]),
    compound_id = kept,
    name = vapply(
      split_names,
      function(n) {
        if (length(n) == 0 || is.na(n[[1]])) NA_character_ else n[[1]]
      },
      character(1)
    ),
    synonyms = vapply(
      split_names,
      function(n) {
        if (length(n) < 2) NA_character_ else paste(n[-1], collapse = "; ")
      },
      character(1)
    ),
    source_url = paste0(KEGG_WEB, "/entry/", kept)
  )
}

# Fetch the names of a set of compounds in chunks of KEGG_LIST_MAX_IDS, or as
# the whole compound list when that would take more than KEGG_LIST_MAX_CHUNKS
# chunks. Returns an envelope whose data is one /list body. A 404 on a chunk
# means KEGG knows none of its ids, so it adds no names and is not a failure.
# Any other failure is returned as it came.
kegg_compound_names <- function(ids, throttle, ...) {
  ids <- unique(ids[grepl("^C[0-9]{5}$", ids)])
  if (length(ids) > KEGG_LIST_MAX_IDS * KEGG_LIST_MAX_CHUNKS) {
    paths <- "list/compound"
  } else {
    chunks <- split(ids, ceiling(seq_along(ids) / KEGG_LIST_MAX_IDS))
    paths <- vapply(
      chunks,
      function(chunk) paste0("list/", paste(chunk, collapse = "+")),
      character(1),
      USE.NAMES = FALSE
    )
  }
  bodies <- character()
  for (path in paths) {
    res <- biohttp::get_text(
      KEGG_URL,
      path = path,
      source = "KEGG",
      throttle = throttle,
      ...
    )
    if (identical(res$status, "no_data")) {
      next
    }
    if (!isTRUE(res$ok)) {
      return(res)
    }
    bodies <- c(bodies, res$data)
  }
  biohttp::status_ok(data = paste(bodies, collapse = "\n"), source = "KEGG")
}

#' KEGG pathways for a human gene
#'
#' Asks KEGG which pathways a human gene is in, then adds each pathway's name.
#'
#' @section Licence:
#' KEGG makes this API available only for academic use by academic users
#' (<https://www.kegg.jp/kegg/rest/>). Non-academic use of KEGG needs a
#' commercial licence, and KEGG sends non-academic users to Pathway Solutions
#' for one (<https://www.kegg.jp/kegg/legal.html>). The same page asks
#' academic users who use KEGG to provide a service to get an academic service
#' provider licence, which comes with the KEGG FTP academic subscription.
#'
#' @section Rate limit:
#' KEGG asks callers to keep to 3 API calls a second and blocks access
#' otherwise. The default `throttle` keeps to that rate.
#'
#' @section Requests:
#' The lookup takes two requests: `/link/pathway/hsa:<entrez>` for the
#' pathway ids, then `/list/pathway/hsa` for the names of every human pathway
#' at once. KEGG's `/list` does not take a human pathway id such as
#' `hsa04010`, and the whole human list is one small request. biohttp caches
#' it, so each later gene costs one request until the cache entry expires. A
#' gene with no pathway needs no second request.
#'
#' A gene KEGG does not know and a gene that is in no pathway get the same
#' answer from KEGG, an empty body, and both come back as `no_data`.
#'
#' @param entrez One NCBI Gene (Entrez) id for a human gene, for example
#'   `4763` or `"4763"`. Leading zeros are dropped. KEGG's human gene ids are
#'   Entrez ids. A symbol does not work here: resolve it first with
#'   [mygene_gene()], which returns `entrez`. More than one value is an error.
#' @param throttle A throttle spec, see [biohttp::req_defaults()]. Defaults to
#'   KEGG's stated limit of 3 calls a second.
#' @param ... Passed to [biohttp::get_text()], for example `timeout`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [kegg_parse_pathways()]: `entrez`, `pathway_id`, `name`, and
#'   `source_url`. `no_data` when KEGG lists no pathway for the gene, or when
#'   `entrez` is not an Entrez id.
#'
#' @references
#' Kanehisa et al. (2025). KEGG: biological systems database as a model of the
#' real world. Nucleic Acids Research 53(D1), D672-D677.
#' \doi{10.1093/nar/gkae909}
#'
#' Service documentation: <https://www.kegg.jp/kegg/rest/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(kegg_gene_pathways(4763))
#' }
#'
#' @export
kegg_gene_pathways <- function(entrez, throttle = KEGG_THROTTLE, ...) {
  check_one_value(
    entrez,
    substitute(entrez),
    "entrez",
    "Call this once per gene."
  )
  id <- kegg_clean_entrez(entrez)
  if (is.null(id)) {
    return(biohttp::status_no_data(
      source = "KEGG",
      detail = "a KEGG pathway lookup needs an NCBI Gene (Entrez) id"
    ))
  }
  res <- biohttp::get_text(
    KEGG_URL,
    path = paste0("link/pathway/hsa:", id),
    source = "KEGG",
    throttle = throttle,
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  if (is.null(kegg_parse_pathways(res$data))) {
    return(biohttp::status_no_data(
      source = "KEGG",
      http = res$http,
      detail = paste0("KEGG lists no pathway for hsa:", id)
    ))
  }
  names <- biohttp::get_text(
    KEGG_URL,
    path = "list/pathway/hsa",
    source = "KEGG",
    throttle = throttle,
    ...
  )
  if (!isTRUE(names$ok) && !identical(names$status, "no_data")) {
    return(names)
  }
  parsed <- kegg_parse_pathways(res$data, names$data)
  biohttp::status_ok(data = parsed, source = "KEGG", http = res$http)
}

#' Compounds in a KEGG pathway
#'
#' Asks KEGG which compounds (metabolites and other small molecules) a pathway
#' map links to, then adds each compound's names.
#'
#' @section Licence:
#' KEGG makes this API available only for academic use by academic users
#' (<https://www.kegg.jp/kegg/rest/>). Non-academic use of KEGG needs a
#' commercial licence, and KEGG sends non-academic users to Pathway Solutions
#' for one (<https://www.kegg.jp/kegg/legal.html>). The same page asks
#' academic users who use KEGG to provide a service to get an academic service
#' provider licence, which comes with the KEGG FTP academic subscription.
#'
#' @section Rate limit:
#' KEGG asks callers to keep to 3 API calls a second and blocks access
#' otherwise. The default `throttle` keeps to that rate.
#'
#' @section The reference map:
#' KEGG links compounds to the reference map, `map00010`, and answers an empty
#' list for the human map, `hsa00010`. So any organism prefix is replaced:
#' `"hsa00010"`, `"path:hsa00010"`, `"map00010"` and `"00010"` all ask for
#' `map00010`, and `pathway_id` in the result is that map.
#'
#' @section Requests:
#' The first request gets the compound ids, and the next ones get their
#' names. KEGG's manual allows 10 ids in one `/list` call, so a map with up to
#' 50 compounds is named in chunks of 10, at most 5 requests. A larger map is
#' named from the whole compound list in one request, about 1 MB, which
#' biohttp then caches. A compound KEGG does not name keeps its row with
#' `name` `NA`.
#'
#' @param pathway One KEGG pathway id, such as `"hsa00010"` or `"map00010"`,
#'   for example a `pathway_id` from [kegg_gene_pathways()]. More than one
#'   value is an error.
#' @param throttle A throttle spec, see [biohttp::req_defaults()]. Defaults to
#'   KEGG's stated limit of 3 calls a second.
#' @param ... Passed to [biohttp::get_text()], for example `timeout`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [kegg_parse_compounds()]: `pathway_id`, `compound_id`, `name`,
#'   `synonyms`, and `source_url`. `no_data` when the map links no compound,
#'   when KEGG has no such map, or when `pathway` is not a pathway id.
#'
#' @inherit kegg_gene_pathways references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(kegg_pathway_compounds("hsa00010"))
#' }
#'
#' @export
kegg_pathway_compounds <- function(pathway, throttle = KEGG_THROTTLE, ...) {
  check_one_value(
    pathway,
    substitute(pathway),
    "pathway",
    "Call this once per pathway."
  )
  map <- kegg_clean_pathway(pathway)
  if (is.null(map)) {
    return(biohttp::status_no_data(
      source = "KEGG",
      detail = "no usable KEGG pathway id was supplied"
    ))
  }
  res <- biohttp::get_text(
    KEGG_URL,
    path = paste0("link/compound/", map),
    source = "KEGG",
    throttle = throttle,
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  linked <- kegg_parse_compounds(res$data)
  if (is.null(linked)) {
    return(biohttp::status_no_data(
      source = "KEGG",
      http = res$http,
      detail = paste0("KEGG lists no compound for ", map)
    ))
  }
  names <- kegg_compound_names(linked$compound_id, throttle = throttle, ...)
  if (!isTRUE(names$ok)) {
    return(names)
  }
  parsed <- kegg_parse_compounds(res$data, names$data)
  biohttp::status_ok(data = parsed, source = "KEGG", http = res$http)
}
