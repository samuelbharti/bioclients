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
# joined by underscores, with its members' symbols joined the same way. Each
# list is in its own alphabetical order, so the nth symbol is not the symbol
# of the nth accession: COMPLEX:P07949_P56159 is written GFRA1_RET, and
# P07949 is RET. `partners` matches the end itself and never a member, so
# asking for PPP2CA returns no edge of a complex that contains PPP2CA.
#
# The edges of those complexes take two more steps. GET /complexes with
# `proteins` lists the complexes that hold a protein. It matches UniProt
# accessions only and sends an empty array for a gene symbol. The id of a
# complex in /interactions is `COMPLEX:` and the `components` of its
# /complexes record joined by underscores, and that id can be sent as a
# partner. All of /complexes is 14 MB, and every directed edge of a complex
# is 4 MB with no evidence, so neither is read whole. On 2026-12-23, 1029
# complexes had a directed edge in the omnipath dataset, and 4 of those were
# not in /complexes.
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

# The most characters of complex ids in one request, counted as they are
# sent, for the same limit. An id is far longer than a symbol, so these
# requests are cut by length.
OMNIPATH_PARTNERS_MAX <- 6000L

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
#' when one of its components is kept, and [omnipath_parse_interactions()]
#' then checks it edge by edge. A resource with no licence purpose is dropped.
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
#'   with `genesymbols=yes` and `fields=sources,references,evidences`: an
#'   array of records. Several such arrays joined into one also work, and an
#'   edge that appears twice is kept once.
#' @param allowed The resources whose licence allows the use in question, for
#'   example `omnipath_parse_resources(resources_body, "commercial")$resource`.
#'   `NULL` keeps everything as OmniPath sent it. Otherwise the filter reads
#'   the `evidences` of each record and keeps the evidence of the allowed
#'   resources only:
#'   * `resources` and `pmids` list what that evidence names.
#'   * An edge whose evidence all comes from allowed resources keeps
#'     OmniPath's direction, sign and consensus columns.
#'   * On an edge the filter removes evidence from, `is_directed`,
#'     `is_stimulation` and `is_inhibition` are worked out again from the
#'     evidence left, and the three consensus columns are `NA`.
#'   * An edge is dropped when no allowed resource gives it a direction,
#'     even if one lists the pair as undirected.
#'   * A resource that passes on other resources' data, such as the composite
#'     CollecTRI2 or ProtMapper, counts on an edge only when one of the
#'     resources it passes on there is allowed.
#'   * A record with no `evidences` is kept as it is when every resource
#'     behind it is allowed, and dropped otherwise.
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
#'     resource gives a sign. `NA` on an edge the licence filter removed
#'     evidence from, because the majority call cannot be redone from what
#'     OmniPath sends.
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
#' # NF1 acting on HRAS, cut down to three of its resources. SPIKE gives the
#' # stimulation, SIGNOR the inhibition, and HPRD lists the pair as
#' # undirected.
#' entry <- function(resource, pmid) {
#'   list(via = NULL, resource = resource, references = list(pmid))
#' }
#' body <- list(list(
#'   source = "P21359", target = "P01112",
#'   source_genesymbol = "NF1", target_genesymbol = "HRAS",
#'   is_directed = TRUE, is_stimulation = TRUE, is_inhibition = TRUE,
#'   consensus_direction = TRUE, consensus_stimulation = FALSE,
#'   consensus_inhibition = TRUE,
#'   sources = list("HPRD", "SIGNOR", "SPIKE"),
#'   references = "HPRD:8628317;SIGNOR:24431436;SPIKE:19718661",
#'   evidences = list(
#'     directed = list(),
#'     undirected = list(entry("HPRD", "8628317")),
#'     positive = list(entry("SPIKE", "19718661")),
#'     negative = list(entry("SIGNOR", "24431436"))
#'   )
#' ))
#' omnipath_parse_interactions(body)
#' # HPRD allows academic use only. Without its evidence the consensus
#' # columns are NA.
#' omnipath_parse_interactions(body, allowed = c("SIGNOR", "SPIKE"))
#' # With SIGNOR alone the edge stays, as inhibition only.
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
  resource_list <- lapply(records, omnipath_sources)
  pmid_list <- lapply(records, function(rec) {
    omnipath_pmids(chr_at(rec, "references"))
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
  if (is.null(allowed)) {
    return(out)
  }

  verdicts <- lapply(
    records,
    omnipath_filter_record,
    allowed = as.character(allowed)
  )
  pick <- function(field) vapply(verdicts, `[[`, logical(1), field)
  changed <- pick("changed")
  for (column in c("is_directed", "is_stimulation", "is_inhibition")) {
    out[[column]][changed] <- pick(column)[changed]
  }
  for (column in c(
    "consensus_direction",
    "consensus_stimulation",
    "consensus_inhibition"
  )) {
    out[[column]][changed] <- NA
  }
  resource_list <- lapply(verdicts, `[[`, "resources")
  pmid_list <- lapply(verdicts, `[[`, "pmids")
  out$resources <- omnipath_join(resource_list)
  out$n_resources <- lengths(resource_list)
  out$pmids <- omnipath_join(pmid_list)
  out$n_references <- lengths(pmid_list)
  out[pick("keep"), , drop = FALSE]
}

# The resource names in a record's `sources`, as OmniPath orders them.
omnipath_sources <- function(rec) {
  unique(as.character(unlist(
    biohttp::pluck_at(rec, "sources", default = list()),
    use.names = FALSE
  )))
}

# The evidence entries of one record, flattened into vectors with one element
# per entry: its `kind` (the list it came from), `resource`, `via`, `key` and
# `refs`, a list of its PubMed ids. NULL when the record has no entries.
#
# `evidences` holds four lists. A signed entry sits in `positive` or
# `negative` and not also in `directed`, so all three give a direction.
# `undirected` gives none. An entry for data that reached OmniPath through
# another resource names that one in `via`, and `sources` writes it as
# `resource_via`, such as SIGNOR_ProtMapper. That is `key`. The lists cover
# every dataset of the pair, the same as `sources` and the flags do.
omnipath_evidence <- function(rec) {
  evidences <- biohttp::pluck_at(rec, "evidences")
  kinds <- c("directed", "undirected", "positive", "negative")
  groups <- lapply(kinds, function(kind) {
    Filter(is.list, biohttp::pluck_at(evidences, kind, default = list()))
  })
  entries <- unlist(groups, recursive = FALSE)
  if (length(entries) == 0) {
    return(NULL)
  }
  resource <- col_chr(entries, "resource")
  via <- col_chr(entries, "via")
  list(
    kind = rep(kinds, lengths(groups)),
    resource = resource,
    via = via,
    key = ifelse(is.na(via), resource, paste0(resource, "_", via)),
    refs = lapply(entries, function(entry) {
      ids <- as.character(unlist(
        biohttp::pluck_at(entry, "references", default = list()),
        use.names = FALSE
      ))
      ids[!is.na(ids) & nzchar(ids)]
    })
  )
}

# The licence filter for one record. Returns whether to keep the edge,
# whether the filter removed any of its evidence, the direction and sign
# flags of the evidence left, and the resources and PubMed ids it names.
omnipath_filter_record <- function(rec, allowed) {
  sources <- omnipath_sources(rec)
  references <- chr_at(rec, "references")
  evidence <- omnipath_evidence(rec)
  if (is.null(evidence)) {
    # With no evidence there is no telling which resource gave the direction
    # or the sign, so the edge stays only when nothing would be removed.
    return(list(
      keep = length(sources) > 0 && all(sources %in% allowed),
      changed = FALSE,
      is_directed = NA,
      is_stimulation = NA,
      is_inhibition = NA,
      resources = sources,
      pmids = omnipath_pmids(references, allowed)
    ))
  }

  ok <- evidence$key %in% allowed
  # A resource that passes on others' data, such as a composite, has an entry
  # of its own next to theirs, and the others name it in `via`. Its entry
  # holds their data, so it counts only when one of them is allowed here.
  own <- is.na(evidence$via) & evidence$resource %in% evidence$via
  ok[own] <- ok[own] & evidence$resource[own] %in% evidence$via[ok]

  kind <- evidence$kind[ok]
  keys <- unique(evidence$key[ok])
  ids <- unique(unlist(evidence$refs[ok], use.names = FALSE))
  directed <- any(kind %in% c("directed", "positive", "negative"))
  changed <- !all(ok)
  list(
    keep = directed || !changed,
    changed = changed,
    is_directed = directed,
    is_stimulation = any(kind == "positive"),
    is_inhibition = any(kind == "negative"),
    # In OmniPath's order, so an edge the filter left alone reads the same as
    # with no filter.
    resources = omnipath_in_order(keys, sources),
    pmids = omnipath_in_order(ids, omnipath_pmids(references, keys))
  )
}

# The unique `values`, those in `order` first and in its order, then the rest.
omnipath_in_order <- function(values, order) {
  values <- unique(as.character(values))
  c(intersect(order, values), setdiff(values, order))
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
# an accession, no blanks, no repeats. A string is split first on every
# character clean_symbol() deletes, such as a comma, a space, ";" or "/",
# because it would turn "TP53, MDM2" into TP53MDM2.
omnipath_ids <- function(genes) {
  genes <- as.character(unlist(genes %||% character(), use.names = FALSE))
  genes <- unlist(strsplit(genes, "[^A-Za-z0-9._-]+"), use.names = FALSE)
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
# Without `members`, a complex end never is, since its id names several
# proteins. With `members`, the accessions known for the set, a complex end
# is inside when every one of its accessions is among them, or every one of
# its symbols is among `ids`.
omnipath_within <- function(edges, ids, members = NULL) {
  every <- function(joined, set) {
    vapply(
      strsplit(joined, "_", fixed = TRUE),
      function(parts) length(parts) > 0 && all(parts %in% set),
      logical(1)
    )
  }
  inside <- function(uniprot, symbol) {
    found <- uniprot %in% ids | symbol %in% ids
    complex <- grepl("^COMPLEX:", uniprot)
    if (!is.null(members) && any(complex)) {
      found[complex] <- every(
        sub("^COMPLEX:", "", uniprot[complex]),
        c(members, ids)
      ) |
        (!is.na(symbol[complex]) & every(symbol[complex], ids))
    }
    found
  }
  edges[
    inside(edges$source_uniprot, edges$source_symbol) &
      inside(edges$target_uniprot, edges$target_symbol),
    ,
    drop = FALSE
  ]
}

# The UniProt accessions of the identifiers asked about. An identifier
# written as an accession is one. For a symbol, they are the accessions
# OmniPath pairs with it on the single-protein ends of `records`. `unknown`
# lists the symbols no record gives an accession for.
omnipath_accessions <- function(ids, records) {
  written <- grepl(OMNIPATH_ACCESSION, ids)
  symbols <- ids[!written]
  uniprot <- c(col_chr(records, "source"), col_chr(records, "target"))
  symbol <- c(
    col_chr(records, "source_genesymbol"),
    col_chr(records, "target_genesymbol")
  )
  paired <- !is.na(uniprot) &
    !grepl("^COMPLEX:", uniprot) &
    !is.na(symbol) &
    symbol %in% symbols
  list(
    accessions = unique(c(ids[written], unname(uniprot[paired]))),
    unknown = setdiff(symbols, symbol[paired])
  )
}

# The complexes in a parsed /complexes response: `id`, as /interactions
# writes a complex, and `accessions` and `symbols`, a list of the members of
# each. A complex listed twice is kept once.
omnipath_complexes <- function(body) {
  records <- Filter(function(rec) is.list(rec) && !is.null(names(rec)), body)
  members <- function(key) {
    lapply(records, function(rec) {
      as.character(unlist(
        biohttp::pluck_at(rec, key, default = list()),
        use.names = FALSE
      ))
    })
  }
  accessions <- members("components")
  symbols <- members("components_genesymbols")
  id <- vapply(
    accessions,
    function(parts) paste0("COMPLEX:", paste(parts, collapse = "_")),
    character(1)
  )
  keep <- lengths(accessions) > 0 & !duplicated(id)
  list(id = id[keep], accessions = accessions[keep], symbols = symbols[keep])
}

# Split complex ids into groups that each fit one request. Every id counts
# its characters as sent: a character outside letters, digits, ".", "_", "~"
# and "-" is sent as three, so the ":" of an id is "%3A". 3 more are for the
# "%2C" that joins it to the next id. The length is worked out here, since
# utils::URLencode() takes one string only before R 4.1.
omnipath_id_groups <- function(complex_ids) {
  escaped <- nchar(gsub("[A-Za-z0-9._~-]", "", complex_ids))
  size <- nchar(complex_ids) + 2L * escaped + 3L
  group <- integer(length(complex_ids))
  current <- 1L
  filled <- 0L
  for (i in seq_along(complex_ids)) {
    if (filled > 0L && filled + size[[i]] > OMNIPATH_PARTNERS_MAX) {
      current <- current + 1L
      filled <- 0L
    }
    group[[i]] <- current
    filled <- filled + size[[i]]
  }
  unname(split(complex_ids, group))
}

# The envelope for a request of the complex steps that failed, or NULL when
# it went through. biohttp calls a 404 no_data, which here would read as a
# gene with no edges, so it becomes an error. Any other failure keeps its
# status. An error body sent with HTTP 200 is an error too.
omnipath_complex_failed <- function(res, step) {
  if (identical(res$status, "no_data")) {
    return(biohttp::status_error(
      source = "OmniPath",
      http = res$http,
      error = res$error %||% "OmniPath sent no answer for the complexes.",
      detail = paste0(step, " failed: ", res$detail %||% res$status)
    ))
  }
  if (!isTRUE(res$ok)) {
    return(res)
  }
  said <- omnipath_error_message(res$data)
  if (!is.null(said)) {
    return(biohttp::status_error(
      source = "OmniPath",
      http = res$http,
      error = "OmniPath did not accept the query.",
      detail = paste0(step, " failed: ", said)
    ))
  }
  NULL
}

# The directed edges of the complexes that hold the genes asked about.
# Returns a list with `records`, `accessions` (those known for the genes),
# `note` (a sentence for `detail` when a symbol could not be looked up) and
# `http`, or with `envelope` when a request failed.
omnipath_complex_records <- function(ids, records, within, license, ...) {
  known <- omnipath_accessions(ids, records)
  note <- NULL
  if (length(known$unknown) > 0) {
    note <- paste0(
      "complexes were not read for ",
      if (length(known$unknown) <= 5) {
        paste(known$unknown, collapse = ", ")
      } else {
        paste0(length(known$unknown), " of the symbols")
      },
      ": OmniPath finds complexes by UniProt accession, and no ",
      "single-protein edge gives the accession of ",
      if (length(known$unknown) == 1) "this symbol" else "these symbols",
      ". Give the accession to read them."
    )
  }
  out <- list(
    records = list(),
    accessions = known$accessions,
    note = note,
    http = NULL
  )
  if (length(known$accessions) == 0) {
    return(out)
  }

  found <- list()
  chunks <- split(
    known$accessions,
    ceiling(seq_along(known$accessions) / OMNIPATH_CHUNK)
  )
  for (i in seq_along(chunks)) {
    res <- biohttp::get_json(
      OMNIPATH_URL,
      path = "complexes",
      query = list(
        proteins = paste(chunks[[i]], collapse = ","),
        format = "json"
      ),
      source = "OmniPath",
      ...
    )
    failed <- omnipath_complex_failed(
      res,
      paste0("the complex list, chunk ", i, " of ", length(chunks), ",")
    )
    if (!is.null(failed)) {
      return(list(envelope = failed))
    }
    found <- c(found, res$data)
    out$http <- res$http
  }
  complexes <- omnipath_complexes(found)
  wanted <- rep(TRUE, length(complexes$id))
  if (within) {
    # Only a complex with every member in the set can be an end of an edge
    # within the set.
    wanted <- vapply(
      seq_along(complexes$id),
      function(i) {
        all(complexes$accessions[[i]] %in% c(known$accessions, ids)) ||
          (length(complexes$symbols[[i]]) > 0 &&
            all(complexes$symbols[[i]] %in% ids))
      },
      logical(1)
    )
  }
  groups <- omnipath_id_groups(complexes$id[wanted])
  for (i in seq_along(groups)) {
    res <- biohttp::get_json(
      OMNIPATH_URL,
      path = "interactions",
      query = omnipath_query(groups[[i]], license),
      source = "OmniPath",
      ...
    )
    failed <- omnipath_complex_failed(
      res,
      paste0("the complex edges, chunk ", i, " of ", length(groups), ",")
    )
    if (!is.null(failed)) {
      return(list(envelope = failed))
    }
    out$records <- c(out$records, res$data)
    out$http <- res$http
  }
  out
}

# The /interactions query for one chunk of identifiers.
omnipath_query <- function(ids, license) {
  list(
    partners = paste(ids, collapse = ","),
    genesymbols = "yes",
    fields = "sources,references,evidences",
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
#' @section Complexes:
#' An end of an edge can be a protein complex. OmniPath matches a gene to an
#' end only when the end is that one protein, so by default the result has
#' no edge where the gene acts, or is acted on, as a member of a complex.
#' ITGB1 has 295 such edges, all of them left out. An edge between the gene
#' itself and a complex it is not part of is returned either way.
#'
#' `complexes = TRUE` adds them. The client asks OmniPath's `/complexes` for
#' the complexes that hold each gene, then asks for the directed edges of
#' those complexes, and puts them through the same licence filter. For one
#' gene this is two more requests: one for its complexes and one for their
#' edges. It is one more when the gene is in no complex, and none when no
#' accession is known for it. A long list or a gene in many complexes takes
#' more, since the genes go to `/complexes` 200 at a time and a request for
#' edges holds about 6000 characters of complex ids.
#'
#' Three limits apply. `/complexes` takes UniProt accessions only. For a
#' symbol, the client uses the accession OmniPath shows on the symbol's
#' single-protein edges. A symbol with no such edge has its complexes left
#' out, and `detail` names it: give the accession for that gene. A subunit
#' that only acts inside a complex is such a gene. A complex
#' that has an edge and is missing from `/complexes` is not found, which
#' was the case for 4 of 1029 complexes in December 2026. And on a complex
#' end, the accessions and the symbols are each in alphabetical order, so
#' the nth symbol does not belong to the nth accession.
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
#' filter too. It reads each resource's licence from OmniPath's `/resources`
#' endpoint and the evidence behind each edge, and keeps the evidence of the
#' resources that allow the use. A resource with no licence entry, such as
#' KEGG, is removed at both levels. `resources` and `pmids` list what the
#' evidence left names. On an edge the filter removed evidence from,
#' `is_directed`, `is_stimulation` and `is_inhibition` are worked out again
#' from the evidence left, and the three consensus columns are `NA`, because
#' OmniPath's majority call cannot be redone from what it sends. An edge the
#' filter left alone keeps all of OmniPath's columns. An edge is dropped when
#' no allowed resource gives it a direction: a pair that a commercial resource
#' lists only as undirected is not returned as directed. A resource that
#' passes on other resources' data, such as the composite CollecTRI2 or
#' ProtMapper, stays on an edge only when one of the resources it passes on
#' there is allowed. At the default commercial level, many edges carry
#' evidence from a resource that level leaves out, so the consensus columns
#' are `NA` on many rows.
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
#' the call fails too, because a network with a piece missing would read as
#' complete. A 404 on one chunk of several is an error, not `no_data`, since
#' it cannot speak for the genes in the other chunks. OmniPath does not
#' document a rate limit, so no `throttle` is applied by default.
#'
#' @param genes Gene symbols or UniProt accessions, or a mix, for example
#'   `c("NF1", "P04637")`. A string is split on any character other than a
#'   letter, a digit, `.`, `_` or `-`, so `"TP53, MDM2"` and `"TP53;MDM2"`
#'   are two genes each.
#' @param within `FALSE`, the default, returns every edge with at least one
#'   end among `genes`. `TRUE` keeps only the edges whose source and target
#'   are both among `genes`, matched by accession or by symbol. A complex end
#'   is never among `genes`, unless `complexes = TRUE`: then a complex is
#'   among them when every one of its members is.
#' @param complexes `FALSE`, the default, leaves out the edges where a gene
#'   takes part as a member of a complex. `TRUE` reads them too. See the
#'   Complexes section.
#' @param license `"commercial"`, the default, keeps the resources whose
#'   licence allows commercial use. `"academic"` also keeps those that allow
#'   academic or non-profit use only. See the Licence section.
#' @param ... Passed to [biohttp::get_json()], for example `throttle` or
#'   `timeout`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [omnipath_parse_interactions()]. `no_data` when no usable identifier was
#'   given, when OmniPath has no edge for them, or when no edge it has gets
#'   its direction from a resource the licence level allows. An error when
#'   the licence table cannot be read or the edges come without their
#'   evidence, since the filter could not run. With `complexes = TRUE`, an
#'   error when the complex list or the edges of the complexes cannot be
#'   read, and `detail` names any symbol whose complexes were left out.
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
#' biohttp::body_or_null(omnipath_interactions("GFRA1", complexes = TRUE))
#' }
#'
#' @export
omnipath_interactions <- function(
  genes,
  within = FALSE,
  license = c("commercial", "academic"),
  complexes = FALSE,
  ...
) {
  license <- match.arg(license)
  if (!is.logical(within) || length(within) != 1L || is.na(within)) {
    stop("`within` has to be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(complexes) || length(complexes) != 1L || is.na(complexes)) {
    stop("`complexes` has to be TRUE or FALSE.", call. = FALSE)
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
  for (i in seq_along(chunks)) {
    res <- biohttp::get_json(
      OMNIPATH_URL,
      path = "interactions",
      query = omnipath_query(chunks[[i]], license),
      source = "OmniPath",
      ...
    )
    # biohttp calls a 404 no_data. With several chunks, no_data from one of
    # them would speak for the genes in the others, which had their own
    # answers or were never asked, so it is an error here. Any other failure
    # keeps its own status, so a timeout still reads as one.
    if (identical(res$status, "no_data") && length(chunks) > 1L) {
      return(biohttp::status_error(
        source = "OmniPath",
        http = res$http,
        error = res$error %||% "OmniPath sent no answer for part of the list.",
        detail = paste0(
          "chunk ",
          i,
          " of ",
          length(chunks),
          " failed: ",
          res$detail %||% res$status
        )
      ))
    }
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

  # The edges where a gene is a member of a complex. `members` stays NULL
  # without them, and a complex end is then never inside a set.
  members <- NULL
  note <- NULL
  if (complexes) {
    added <- omnipath_complex_records(ids, records, within, license, ...)
    if (!is.null(added$envelope)) {
      return(added$envelope)
    }
    records <- c(records, added$records)
    members <- added$accessions
    note <- added$note
    http <- added$http %||% http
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
      detail = paste(
        c(
          paste0("OmniPath has no directed interactions for ", label),
          note
        ),
        collapse = ". "
      )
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
  allowed <- omnipath_parse_resources(licences$data, license)$resource
  # An empty list would drop every edge, and the call would report no_data
  # for a set that has edges. It comes from a /resources response that is not
  # an object keyed by resource, a licence sent as a string, or purposes
  # spelled in a way no level matches.
  if (length(allowed) == 0) {
    return(biohttp::status_error(
      source = "OmniPath",
      http = licences$http,
      error = "OmniPath sent a licence table the client cannot read.",
      detail = paste0(
        "the licence table could not be read: no resource in the /resources ",
        "response has a licence that allows ",
        license,
        " use"
      )
    ))
  }
  # The filter reads the evidence of each edge. Without it, every edge with a
  # resource the licence leaves out would be dropped.
  bare <- vapply(
    records,
    function(rec) {
      is.list(rec) && !is.list(biohttp::pluck_at(rec, "evidences"))
    },
    logical(1)
  )
  if (any(bare)) {
    return(biohttp::status_error(
      source = "OmniPath",
      http = http,
      error = "OmniPath sent edges without their evidence.",
      detail = paste0(
        sum(bare),
        " of ",
        length(records),
        " edges came without the evidence the licence filter reads"
      )
    ))
  }

  edges <- omnipath_parse_interactions(records, allowed)
  if (within) {
    edges <- omnipath_within(edges, ids, members)
  }
  if (nrow(edges) == 0) {
    return(biohttp::status_no_data(
      source = "OmniPath",
      http = http,
      detail = paste(
        c(
          paste0(
            "OmniPath has no directed interactions ",
            if (within) "among " else "for ",
            label,
            " from resources that allow ",
            license,
            " use"
          ),
          note
        ),
        collapse = ". "
      )
    ))
  }
  biohttp::envelope(
    "ok",
    data = edges,
    source = "OmniPath",
    http = http,
    detail = note
  )
}
