# OmniPath: directed, signed molecular interactions.
#
# GET /interactions for the edges, and GET /resources for the licence of each
# resource, which the licence filter needs. biohttp caches /resources, so a
# session pays for it once.
#
# The server filters on `directed` both ways. With no value it sends directed
# edges only, and `directed=no` sends only the undirected ones. The client
# sends `directed=yes`, so a change to the server default cannot swap one
# answer for the other.
#
# An end can be a complex, written `COMPLEX:` and its members' accessions
# joined by underscores, with its members' symbols joined the same way.
# `partners` matches the end itself and never a member, so asking for PPP2CA
# returns no edge of a complex that contains PPP2CA.
#
# `sources` is a JSON array of resource names. `references` is one string of
# `resource:PMID` pairs joined by semicolons, and "" for a record with no
# reference.
#
# A parameter value the server does not know gets HTTP 200 and a body that is
# an array holding an array holding one message, such as "Something is not
# entirely good: ==> Unknown values for argument `license`: `bogus`". Read as
# records, that body has no edges, so the client checks for it and returns an
# error envelope in place of no_data.
#
# The server sends the same records for every `license` value, so the client
# filters on the licence /resources gives for each resource. The levels follow
# LICENSE_RANKS in the server code (saezlab/omnipath-server). /resources
# writes the non-profit purpose as `non_profit` for some resources and
# `nonprofit` for others, so OMNIPATH_PURPOSES lists both.
#
# Endpoint: https://omnipathdb.org

OMNIPATH_URL <- "https://omnipathdb.org"
OMNIPATH_HUMAN <- 9606L

# Identifiers per request. 200 identifiers of 25 characters, each with a %2C,
# make under 6 KB, against the server's limit of about 8 KB.
OMNIPATH_CHUNK <- 200L

# The licence purposes, as /resources writes them, that each level of the
# `license` argument accepts.
OMNIPATH_PURPOSES <- list(
  commercial = c("commercial", "for_profit", "forprofit"),
  academic = c(
    "commercial",
    "for_profit",
    "forprofit",
    "academic",
    "non_profit",
    "nonprofit"
  )
)

# The UniProt accession format, from UniProt's help page on accession
# numbers, with an optional isoform or version suffix.
OMNIPATH_ACCESSION <- paste0(
  "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})",
  "([-.][0-9]+)?$"
)

#' Turn an OmniPath resources response into a licence table
#'
#' Needs no network. Keeps the resources whose licence allows the use named in
#' `license`. A composite resource, which carries no licence of its own, is kept
#' when one of its components is kept. A resource with no licence purpose is
#' dropped.
#'
#' @param body A parsed OmniPath `/resources` response: an object keyed by
#'   resource name.
#' @param license `"commercial"` keeps the resources whose licence allows
#'   commercial use. `"academic"` also keeps those that allow academic or
#'   non-profit use only.
#'
#' @return A tibble of `resource`, `license` (the licence name, such as
#'   `"CC BY 4.0"`), `purpose` (the use it allows, as OmniPath writes it), and
#'   `license_url`, one row per resource kept. Zero rows when none is kept.
#'
#' @inherit omnipath_interactions references
#'
#' @examples
#' body <- list(
#'   SIGNOR = list(license = list(name = "CC BY 4.0", purpose = "commercial")),
#'   Wang = list(license = list(name = "CC BY-NC 3.0", purpose = "academic"))
#' )
#' omnipath_parse_resources(body, "commercial")
#' omnipath_parse_resources(body, "academic")
#'
#' @export
omnipath_parse_resources <- function(
  body,
  license = c("commercial", "academic")
) {
  license <- match.arg(license)
  empty <- tibble::tibble(
    resource = character(),
    license = character(),
    purpose = character(),
    license_url = character()
  )
  if (
    is.null(body) || !is.list(body) || length(body) == 0 || is.null(names(body))
  ) {
    return(empty)
  }
  resource <- names(body)
  purpose <- unname(col_chr(body, "license", "purpose"))
  keep <- !is.na(purpose) & purpose %in% OMNIPATH_PURPOSES[[license]]
  # One pass, as the server does it: a composite counts when a resource kept
  # above is among its components. The composite itself is in that list, but
  # it was not kept above, so it never counts for itself.
  kept <- resource[keep]
  for (i in which(purpose %in% "composite")) {
    components <- as.character(unlist(
      biohttp::pluck_at(body[[i]], "components"),
      use.names = FALSE
    ))
    keep[i] <- any(components %in% kept)
  }
  name <- unname(col_chr(body, "license", "name"))
  url <- unname(col_chr(body, "license", "url"))
  out <- tibble::tibble(
    resource = resource,
    license = name,
    purpose = purpose,
    license_url = ifelse(!is.na(url) & nzchar(url), url, NA_character_)
  )
  out[keep & !is.na(resource) & nzchar(resource), , drop = FALSE]
}

#' Turn an OmniPath interactions response into an edge table
#'
#' Needs no network. One row per directed edge, keyed on the pair of UniProt
#' accessions, because one symbol can stand for two proteins: CDKN2A maps to
#' P42771 and Q8N726, and each has its own edge to MDM2.
#'
#' @param body A parsed OmniPath `/interactions` response in JSON, asked for
#'   with `genesymbols=yes` and `fields=sources,references`: an array of
#'   records. Several such arrays joined into one also work, and an edge that
#'   appears twice is kept once.
#' @param allowed The resources whose licence allows the use in question, for
#'   example `omnipath_parse_resources(resources_body, "commercial")$resource`.
#'   Every other resource is removed from `resources` and `pmids`, and an edge
#'   with no resource left is dropped. `NULL` keeps everything.
#'
#' @return A tibble with one row per edge:
#'   * `source_uniprot`, `target_uniprot`: the UniProt accessions of the
#'     protein that acts and the protein acted on. A complex is written
#'     `COMPLEX:` and its members' accessions joined by underscores.
#'   * `source_symbol`, `target_symbol`: their gene symbols. A complex has
#'     its members' symbols joined by underscores.
#'   * `is_directed`, `is_stimulation`, `is_inhibition`: whether any resource
#'     gives the edge a direction, a stimulating effect, or an inhibiting
#'     effect. An edge can be both stimulating and inhibiting.
#'   * `consensus_direction`, `consensus_stimulation`, `consensus_inhibition`:
#'     OmniPath's majority call over the evidence behind the pair, counted in
#'     resource and reference pairs. The direction is `TRUE` when this way
#'     round has at least as much support as the reverse. The two sign
#'     columns can be `TRUE` only on such a row: the sign with more support
#'     is `TRUE`, both are `TRUE` on a tie, and both are `FALSE` when no
#'     resource gives a sign.
#'   * `resources`: the resources behind the edge, joined by `";"`.
#'   * `n_resources`: how many there are.
#'   * `pmids`: the PubMed ids those resources cite, unique, joined by `";"`.
#'     `NA` when there are none.
#'   * `n_references`: how many unique PubMed ids there are.
#'
#'   Zero rows when there are no edges.
#'
#' @inherit omnipath_interactions references
#'
#' @examples
#' # NF1 acting on HRAS, cut down to two of its resources.
#' body <- list(list(
#'   source = "P21359", target = "P01112",
#'   source_genesymbol = "NF1", target_genesymbol = "HRAS",
#'   is_directed = TRUE, is_stimulation = TRUE, is_inhibition = TRUE,
#'   consensus_direction = TRUE, consensus_stimulation = FALSE,
#'   consensus_inhibition = TRUE,
#'   sources = list("HPRD", "SIGNOR"),
#'   references = "HPRD:8628317;SIGNOR:24431436"
#' ))
#' omnipath_parse_interactions(body)
#' # HPRD allows academic use only.
#' omnipath_parse_interactions(body, allowed = "SIGNOR")
#'
#' @export
omnipath_parse_interactions <- function(body, allowed = NULL) {
  if (is.null(body) || !is.list(body) || length(body) == 0) {
    return(omnipath_empty_edges())
  }
  # Keep only records. The error body is an array of plain strings and has
  # none.
  records <- Filter(function(rec) is.list(rec) && !is.null(names(rec)), body)
  if (length(records) == 0) {
    return(omnipath_empty_edges())
  }
  source <- col_chr(records, "source")
  target <- col_chr(records, "target")
  keep <- !is.na(source) & nzchar(source) & !is.na(target) & nzchar(target)
  # The same pair from two chunks is the same record.
  keep <- keep & !duplicated(paste(source, target, sep = "\r"))
  records <- records[keep]
  source <- source[keep]
  target <- target[keep]

  # These are not named after the columns they fill. Inside tibble(),
  # `resources` and `pmids` would mean the joined columns just built, so
  # lengths() there would count one string per row.
  resource_list <- lapply(records, function(rec) {
    names <- unique(as.character(unlist(
      biohttp::pluck_at(rec, "sources", default = list()),
      use.names = FALSE
    )))
    if (!is.null(allowed)) {
      names <- names[names %in% allowed]
    }
    names
  })
  pmid_list <- lapply(records, function(rec) {
    omnipath_pmids(chr_at(rec, "references"), allowed)
  })

  out <- tibble::tibble(
    source_uniprot = source,
    target_uniprot = target,
    source_symbol = col_chr(records, "source_genesymbol"),
    target_symbol = col_chr(records, "target_genesymbol"),
    is_directed = omnipath_flag(records, "is_directed"),
    is_stimulation = omnipath_flag(records, "is_stimulation"),
    is_inhibition = omnipath_flag(records, "is_inhibition"),
    consensus_direction = omnipath_flag(records, "consensus_direction"),
    consensus_stimulation = omnipath_flag(records, "consensus_stimulation"),
    consensus_inhibition = omnipath_flag(records, "consensus_inhibition"),
    resources = omnipath_join(resource_list),
    n_resources = lengths(resource_list),
    pmids = omnipath_join(pmid_list),
    n_references = lengths(pmid_list)
  )
  if (!is.null(allowed)) {
    out <- out[out$n_resources > 0L, , drop = FALSE]
  }
  out
}

# The edge table with no rows, so an empty answer has the same columns as a
# full one.
omnipath_empty_edges <- function() {
  tibble::tibble(
    source_uniprot = character(),
    target_uniprot = character(),
    source_symbol = character(),
    target_symbol = character(),
    is_directed = logical(),
    is_stimulation = logical(),
    is_inhibition = logical(),
    consensus_direction = logical(),
    consensus_stimulation = logical(),
    consensus_inhibition = logical(),
    resources = character(),
    n_resources = integer(),
    pmids = character(),
    n_references = integer()
  )
}

# A logical field from each record. NA when it is absent, so a field the
# request did not ask for never reads as FALSE.
omnipath_flag <- function(records, key) {
  vapply(
    records,
    function(rec) {
      value <- biohttp::pluck_at(rec, key, default = NA)
      if (length(value) == 0) NA else as.logical(value[[1]])
    },
    logical(1)
  )
}

# Join each character vector with ";", NA for an empty one.
omnipath_join <- function(values) {
  vapply(
    values,
    function(x) if (length(x) == 0) NA_character_ else paste(x, collapse = ";"),
    character(1)
  )
}

# The unique PubMed ids in one `references` string of resource:PMID pairs.
# With `allowed`, only the pairs whose resource is allowed count, and a pair
# with no resource prefix is dropped, because its licence cannot be known.
omnipath_pmids <- function(references, allowed = NULL) {
  if (is.na(references) || !nzchar(references)) {
    return(character())
  }
  tokens <- trimws(strsplit(references, ";", fixed = TRUE)[[1]])
  tokens <- tokens[nzchar(tokens)]
  has_prefix <- grepl(":", tokens, fixed = TRUE)
  prefix <- ifelse(has_prefix, sub(":.*$", "", tokens), NA_character_)
  id <- ifelse(has_prefix, sub("^[^:]*:", "", tokens), tokens)
  if (!is.null(allowed)) {
    id <- id[!is.na(prefix) & prefix %in% allowed]
  }
  unique(id[nzchar(id)])
}

# The message in an error body, or NULL for a body of records. See the header
# note on errors sent with HTTP 200.
omnipath_error_message <- function(body) {
  if (!is.list(body) || length(body) == 0) {
    return(NULL)
  }
  first <- body[[1]]
  if (is.list(first) && !is.null(names(first))) {
    return(NULL)
  }
  text <- unlist(body, use.names = FALSE)
  if (!is.character(text) || length(text) == 0) {
    return(NULL)
  }
  paste(trimws(text), collapse = " ")
}

# Clean a list of gene symbols and UniProt accessions into what OmniPath
# matches: upper case, "orf" kept lower case, no isoform or version suffix on
# an accession, no blanks, no repeats.
omnipath_ids <- function(genes) {
  genes <- as.character(unlist(genes %||% character(), use.names = FALSE))
  ids <- vapply(
    genes,
    function(x) clean_symbol(x) %||% NA_character_,
    character(1),
    USE.NAMES = FALSE
  )
  ids <- toupper(ids[!is.na(ids)])
  ids <- sub("^(C[0-9XY]+)ORF([0-9])", "\\1orf\\2", ids)
  accession <- grepl(OMNIPATH_ACCESSION, ids)
  ids[accession] <- sub("[-.][0-9]+$", "", ids[accession])
  unique(ids)
}

# The edges whose two ends are both among `ids`, by accession or by symbol.
# A complex end never is, since its id names several proteins.
omnipath_within <- function(edges, ids) {
  inside <- function(uniprot, symbol) uniprot %in% ids | symbol %in% ids
  edges[
    inside(edges$source_uniprot, edges$source_symbol) &
      inside(edges$target_uniprot, edges$target_symbol),
    ,
    drop = FALSE
  ]
}

# The /interactions query for one chunk of identifiers.
omnipath_query <- function(ids, license) {
  list(
    partners = paste(ids, collapse = ","),
    genesymbols = "yes",
    fields = "sources,references",
    directed = "yes",
    datasets = "omnipath",
    organisms = OMNIPATH_HUMAN,
    license = license,
    format = "json"
  )
}

#' Directed, signed interactions for a set of human proteins
#'
#' Who acts on whom, and whether the effect is stimulation or inhibition, for
#' the edges that touch the genes you name. Each edge carries the resources
#' and PubMed ids behind it. STRING ([string_network()]) gives edges with no
#' direction or sign; this gives the direction and the sign.
#'
#' The edges come from OmniPath's default `omnipath` dataset, human only.
#' Only directed edges are returned.
#'
#' @section Licence:
#' OmniPath does not put its own licence on the data it serves: each record
#' keeps the licence of the resources behind it. Some of those allow academic
#' or non-commercial use only. Wang is CC BY-NC 3.0 and PhosphoSite is
#' CC BY-NC-SA 3.0, for example. OmniPath's `license` query value is meant to
#' filter for this. By default the server serves the records from resources
#' that allow academic use. With `license=commercial` it is meant to serve
#' only the records backed by a resource that allows commercial use.
#'
#' This client defaults to `"commercial"`. Anyone can install the package,
#' including someone working in a company, and this level keeps only the
#' resources whose licence allows commercial use. Their other terms still
#' apply, such as attribution for CC BY. For academic work,
#' `license = "academic"` adds the resources that allow academic or
#' non-profit use only.
#'
#' The server returns the same records for every `license` value, including
#' records whose only resource is non-commercial, so the client applies the
#' filter too. It reads each resource's licence from
#' OmniPath's `/resources` endpoint, removes the resources that do not allow
#' the use from `resources` and `pmids`, and drops an edge with no resource
#' left. A composite resource, such as CollecTRI2, is kept when one of its
#' components is kept. A resource with no licence entry is removed. The
#' direction, sign and consensus columns are OmniPath's own, worked out over
#' every resource behind the edge, and the filter does not change them.
#'
#' OmniPath also has `license=ignore`, which needs a password from the
#' OmniPath team. Without the password the server falls back to its default,
#' so this client does not offer it. The licence of each resource is listed at
#' <https://omnipathdb.org/info>.
#'
#' @section Identifiers:
#' OmniPath matches symbols and accessions with case: `nf1` finds nothing.
#' The client upper-cases every identifier, except the "orf" in a symbol such
#' as `C9orf72`. An isoform or version suffix on a UniProt accession is
#' dropped, because OmniPath keys proteins on the canonical accession. An
#' identifier OmniPath does not know finds nothing, the same as a protein with
#' no edges, and the response does not say which it was.
#'
#' @section Long lists and rate limit:
#' The server refuses a request line over about 8 KB, so a list is sent in
#' chunks of 200 identifiers, one request after another. If any request fails,
#' the call returns that failing envelope: a network with a piece missing
#' would read as complete. OmniPath does not document a rate limit, so no
#' `throttle` is applied by default.
#'
#' @param genes Gene symbols or UniProt accessions, or a mix, for example
#'   `c("NF1", "P04637")`.
#' @param within `FALSE`, the default, returns every edge with at least one
#'   end among `genes`. `TRUE` keeps only the edges whose source and target
#'   are both among `genes`, matched by accession or by symbol. A complex end
#'   is never among `genes`.
#' @param license `"commercial"`, the default, keeps the resources whose
#'   licence allows commercial use. `"academic"` also keeps those that allow
#'   academic or non-profit use only. See the Licence section.
#' @param ... Passed to [biohttp::get_json()], for example `throttle` or
#'   `timeout`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [omnipath_parse_interactions()]. `no_data` when no usable identifier was
#'   given, when OmniPath has no edge for them, or when every edge it has
#'   comes only from resources the licence level leaves out.
#'
#' @references
#' Turei et al. (2026). OmniPath: integrated knowledgebase for multi-omics
#' analysis. Nucleic Acids Research 54(D1), D652-D660.
#' \doi{10.1093/nar/gkaf1126}
#'
#' Service documentation: <https://omnipathdb.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(omnipath_interactions(c("TP53", "MDM2")))
#' biohttp::body_or_null(
#'   omnipath_interactions(c("TP53", "MDM2", "CDKN2A"), within = TRUE)
#' )
#' }
#'
#' @export
omnipath_interactions <- function(
  genes,
  within = FALSE,
  license = c("commercial", "academic"),
  ...
) {
  license <- match.arg(license)
  if (!is.logical(within) || length(within) != 1L || is.na(within)) {
    stop("`within` has to be TRUE or FALSE.", call. = FALSE)
  }
  ids <- omnipath_ids(genes)
  if (length(ids) == 0) {
    return(biohttp::status_no_data(
      source = "OmniPath",
      detail = "no usable gene symbols or UniProt accessions were supplied"
    ))
  }
  if (within && length(ids) < 2) {
    return(biohttp::status_no_data(
      source = "OmniPath",
      detail = "edges within a set need at least two genes"
    ))
  }

  # The chunks go one after another, because OmniPath documents no rate limit
  # to size a parallel batch against.
  chunks <- split(ids, ceiling(seq_along(ids) / OMNIPATH_CHUNK))
  records <- list()
  http <- NA_integer_
  for (chunk in chunks) {
    res <- biohttp::get_json(
      OMNIPATH_URL,
      path = "interactions",
      query = omnipath_query(chunk, license),
      source = "OmniPath",
      ...
    )
    if (!isTRUE(res$ok)) {
      return(res)
    }
    said <- omnipath_error_message(res$data)
    if (!is.null(said)) {
      return(biohttp::status_error(
        source = "OmniPath",
        http = res$http,
        error = "OmniPath did not accept the query.",
        detail = said
      ))
    }
    records <- c(records, res$data)
    http <- res$http
  }

  label <- if (length(ids) <= 5) {
    paste(ids, collapse = ", ")
  } else {
    paste0(length(ids), " genes")
  }
  if (length(records) == 0) {
    return(biohttp::status_no_data(
      source = "OmniPath",
      http = http,
      detail = paste0("OmniPath has no directed interactions for ", label)
    ))
  }

  licences <- biohttp::get_json(
    OMNIPATH_URL,
    path = "resources",
    query = list(format = "json"),
    source = "OmniPath",
    ...
  )
  if (!isTRUE(licences$ok)) {
    return(licences)
  }
  # With no table to check against, every edge would be dropped, and the call
  # would report no_data for a set that has edges.
  if (!is.list(licences$data) || is.null(names(licences$data))) {
    return(biohttp::status_error(
      source = "OmniPath",
      http = licences$http,
      error = "OmniPath sent no licence table.",
      detail = "the /resources response is not an object keyed by resource"
    ))
  }
  allowed <- omnipath_parse_resources(licences$data, license)$resource

  edges <- omnipath_parse_interactions(records, allowed)
  if (within) {
    edges <- omnipath_within(edges, ids)
  }
  if (nrow(edges) == 0) {
    return(biohttp::status_no_data(
      source = "OmniPath",
      http = http,
      detail = paste0(
        "OmniPath has no directed interactions ",
        if (within) "among " else "for ",
        label,
        " from resources that allow ",
        license,
        " use"
      )
    ))
  }
  biohttp::status_ok(data = edges, source = "OmniPath", http = http)
}
