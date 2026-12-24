# UniProt: curated disease involvement, and protein sequence features.
#
# The curated-disease data comes from rest.uniprot.org and the sequence features
# from the EBI Proteins API at www.ebi.ac.uk. They are different services with
# different availability, so they carry different `source` labels and land on
# different circuit breakers. One being down does not take the other out.

UNIPROT_URL <- "https://rest.uniprot.org/uniprotkb"
UNIPROT_DISEASE_WEB <- "https://www.uniprot.org/diseases"
PROTEINS_URL <- "https://www.ebi.ac.uk/proteins/api"

# The feature types to ask for when placing a variant in a protein's
# architecture. UniProt has many more, most of which are noise for that question.
UNIPROT_FEATURE_TYPES <- c(
  "DOMAIN",
  "REGION",
  "MOTIF",
  "REPEAT",
  "ZN_FING",
  "DNA_BIND",
  "CA_BIND",
  "NP_BIND",
  "ACT_SITE",
  "BINDING",
  "SITE"
)

# Readable labels for UniProt's terse type codes.
UNIPROT_FEATURE_LABELS <- c(
  DOMAIN = "Domain",
  REGION = "Region",
  MOTIF = "Motif",
  REPEAT = "Repeat",
  ZN_FING = "Zinc finger",
  DNA_BIND = "DNA binding",
  CA_BIND = "Calcium binding",
  NP_BIND = "Nucleotide binding",
  ACT_SITE = "Active site",
  BINDING = "Binding site",
  SITE = "Site"
)

#' Turn a UniProtKB entry into a curated-disease table
#'
#' Needs no network. Reads the `DISEASE` comments of an entry.
#'
#' @section The causal distinction:
#' UniProt's disease notes separate two very different claims. "The disease is
#' caused by variants affecting the gene" is a Mendelian statement; "may be
#' involved in the pathogenesis" is far weaker, and so is "The disease may be
#' caused by variants affecting the gene". All arrive as `DISEASE` comments, so
#' treating them alike would promote a speculative association to a causal
#' one. `causal` carries the distinction, read from the first sentence of the
#' note: it is `TRUE` when that sentence says "caused by" without "may be" in
#' front of it. UniProt states the claim in the first sentence. A later
#' sentence can say "caused by" about something else, such as the mechanism
#' or variants in another gene, so it is not read.
#'
#' @param body A parsed UniProtKB entry.
#'
#' @return A tibble of `id`, `name`, `acronym`, `mim`, `causal`, and
#'   `source_url`. `NULL` when the entry curates no disease involvement.
#'
#' @inherit uniprot_diseases references
#'
#' @examples
#' body <- list(comments = list(list(
#'   commentType = "DISEASE",
#'   disease = list(
#'     diseaseAccession = "DI-00218", diseaseId = "Li-Fraumeni syndrome",
#'     acronym = "LFS", diseaseCrossReference = list(database = "MIM", id = "151623")
#'   ),
#'   note = list(texts = list(list(value = "The disease is caused by variants")))
#' )))
#' uniprot_parse_diseases(body)
#'
#' @export
uniprot_parse_diseases <- function(body) {
  comments <- biohttp::pluck_at(body, "comments")
  if (is.null(comments) || length(comments) == 0) {
    return(NULL)
  }
  rows <- list()
  for (comment in comments) {
    if (!identical(biohttp::pluck_at(comment, "commentType"), "DISEASE")) {
      next
    }
    disease <- biohttp::pluck_at(comment, "disease")
    id <- as.character(
      biohttp::pluck_at(disease, "diseaseAccession", default = "")
    )
    name <- as.character(biohttp::pluck_at(disease, "diseaseId", default = ""))
    # A comment naming no disease carries nothing a caller can ground on.
    if (!nzchar(id) || !nzchar(name)) {
      next
    }
    xref <- biohttp::pluck_at(disease, "diseaseCrossReference")
    mim <- if (identical(biohttp::pluck_at(xref, "database"), "MIM")) {
      chr_at(xref, "id")
    } else {
      NA_character_
    }
    texts <- col_chr(biohttp::pluck_at(comment, "note", "texts"), "value")
    note <- paste(texts[!is.na(texts)], collapse = " ")
    # The first sentence ends at the first full stop that a space follows, so
    # the point in "3.3-kb" does not end it.
    lead <- tolower(sub("\\.\\s.*$", "", note))
    rows[[length(rows) + 1L]] <- list(
      id = id,
      name = name,
      acronym = as.character(
        biohttp::pluck_at(disease, "acronym", default = "")
      ),
      mim = mim,
      # "may be caused by" also holds "caused by", and it is the weaker claim.
      causal = grepl("(?<!may be )caused by", lead, perl = TRUE)
    )
  }
  if (length(rows) == 0) {
    return(NULL)
  }
  ids <- vapply(rows, function(row) row$id, character(1))
  tibble::tibble(
    id = ids,
    name = vapply(rows, function(row) row$name, character(1)),
    acronym = vapply(rows, function(row) row$acronym, character(1)),
    mim = vapply(rows, function(row) row$mim, character(1)),
    causal = vapply(rows, function(row) isTRUE(row$causal), logical(1)),
    source_url = paste0(UNIPROT_DISEASE_WEB, "/", ids)
  )
}

#' Turn an EBI Proteins features response into a table
#'
#' Needs no network. Sorted by start position.
#'
#' @param body A parsed EBI Proteins `features` response.
#'
#' @return A tibble of `type`, `label`, `description`, `begin`, and `end`. A
#'   zero-row tibble when the entry has no features of the requested types,
#'   because "this protein has no annotated domains" is a real answer.
#'
#' @inherit uniprot_features references
#'
#' @examples
#' body <- list(features = list(
#'   list(type = "DOMAIN", description = "Protein kinase", begin = "457", end = "717")
#' ))
#' uniprot_parse_features(body)
#'
#' @export
uniprot_parse_features <- function(body) {
  empty <- tibble::tibble(
    type = character(),
    label = character(),
    description = character(),
    begin = integer(),
    end = integer()
  )
  features <- biohttp::pluck_at(body, "features")
  if (is.null(features) || length(features) == 0) {
    return(empty)
  }
  type <- col_chr(features, "type")
  labelled <- unname(UNIPROT_FEATURE_LABELS[type])
  out <- tibble::tibble(
    type = type,
    # An unmapped code falls back to itself, so a new UniProt feature type still
    # gets a label.
    label = ifelse(is.na(labelled), type, labelled),
    description = col_chr(features, "description"),
    # begin and end arrive as strings.
    begin = suppressWarnings(as.integer(col_chr(features, "begin"))),
    end = suppressWarnings(as.integer(col_chr(features, "end")))
  )
  out[order(out$begin), , drop = FALSE]
}

#' The features spanning a residue position
#'
#' Needs no network. Returns the annotated domains, sites, or regions that
#' contain a given residue.
#'
#' @param features A feature tibble from [uniprot_parse_features()].
#' @param position A residue position.
#'
#' @return The rows of `features` whose `begin`/`end` span `position`.
#'
#' @inherit uniprot_features references
#'
#' @examples
#' features <- uniprot_parse_features(list(features = list(
#'   list(type = "DOMAIN", description = "Kinase", begin = "457", end = "717")
#' )))
#' uniprot_features_at(features, 600)
#' uniprot_features_at(features, 100)
#'
#' @export
uniprot_features_at <- function(features, position) {
  if (!is.data.frame(features) || nrow(features) == 0) {
    return(features)
  }
  pos <- suppressWarnings(as.integer(position))
  if (length(pos) != 1L || is.na(pos)) {
    return(features[0, , drop = FALSE])
  }
  features[
    !is.na(features$begin) &
      !is.na(features$end) &
      features$begin <= pos &
      features$end >= pos,
    ,
    drop = FALSE
  ]
}

# TRUE for an isoform accession such as P04637-2.
uniprot_is_isoform <- function(accession) {
  grepl("-[0-9]+$", accession)
}

# The accession of the entry an isoform belongs to: P04637 for P04637-2.
uniprot_canonical <- function(accession) {
  sub("-[0-9]+$", "", accession)
}

# The sentence that says why an inactive entry has no data, with the
# accessions that replaced it. NULL for an active entry.
#
# UniProt answers a demerged or deleted accession with HTTP 200 and an entry
# of type "Inactive" that has no comments.
uniprot_inactive_detail <- function(body, accession) {
  if (!identical(biohttp::pluck_at(body, "entryType"), "Inactive")) {
    return(NULL)
  }
  reason <- biohttp::pluck_at(body, "inactiveReason")
  type <- tolower(chr_at(reason, "inactiveReasonType"))
  why <- chr_at(reason, "deletedReason")
  moved <- as.character(unlist(biohttp::pluck_at(reason, "mergeDemergeTo")))
  paste0(
    accession,
    " is no longer an active UniProt entry",
    if (!is.na(type)) {
      paste0(" (", type, if (!is.na(why)) paste0(": ", why), ")")
    },
    ".",
    if (length(moved) > 0) {
      paste0(
        " UniProt replaced it with ",
        paste(moved, collapse = ", "),
        ". Call again with one of them."
      )
    }
  )
}

#' Diseases UniProt curates for an accession
#'
#' @section Isoform and inactive accessions:
#' UniProt keeps disease comments on the entry and returns none for an
#' isoform accession such as `"P04637-2"`. That gives `no_data`, and `detail`
#' names the entry accession to ask for.
#'
#' An accession UniProt has demerged or deleted, such as `"P62158"`, also
#' gives `no_data`. `detail` says the entry is inactive, with UniProt's
#' reason and the accessions that replaced it.
#'
#' @param accession One UniProt accession, for example `"P04637"`. An isoform
#'   suffix (`"P04637-2"`) is kept and a trailing version (`"P15056.255"`, the
#'   form VEP writes) is dropped. Any other punctuation makes the accession
#'   unusable and gives `no_data`. More than one value is an error.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [uniprot_parse_diseases()]. `no_data`, with the reason in `detail`, when
#'   the entry curates no disease involvement, is inactive, or is asked for
#'   by an isoform accession.
#'
#' @references
#' The UniProt Consortium (2025). UniProt: the Universal Protein
#' Knowledgebase in 2025. Nucleic Acids Research 53(D1), D609-D617.
#' \doi{10.1093/nar/gkae1010}
#'
#' Service documentation: <https://www.uniprot.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(uniprot_diseases("P04637"))
#' }
#'
#' @export
uniprot_diseases <- function(accession, ...) {
  cleaned <- clean_accession(accession)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "UniProt",
      detail = "no usable UniProt accession was supplied"
    ))
  }
  res <- biohttp::get_json(
    UNIPROT_URL,
    path = paste0(cleaned, ".json"),
    query = list(fields = "cc_disease"),
    source = "UniProt",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- uniprot_parse_diseases(res$data)
  if (is.null(parsed)) {
    detail <- uniprot_inactive_detail(res$data, cleaned)
    if (is.null(detail) && uniprot_is_isoform(cleaned)) {
      detail <- paste0(
        "UniProt keeps disease comments on the entry and returns none for ",
        "the isoform accession ",
        cleaned,
        ". Call uniprot_diseases(\"",
        uniprot_canonical(cleaned),
        "\") for the entry."
      )
    }
    return(biohttp::status_no_data(
      source = "UniProt",
      http = res$http,
      detail = detail %||%
        paste0("UniProt curates no disease involvement for ", cleaned)
    ))
  }
  biohttp::status_ok(data = parsed, source = "UniProt", http = res$http)
}

#' Sequence features for an accession
#'
#' From the EBI Proteins API, which is a different host to [uniprot_diseases()].
#'
#' @section Isoform accessions:
#' The Proteins API lists domains, regions and sites on the canonical
#' accession. For an isoform accession such as `"P04637-2"` it answers with an
#' empty list, which would read as a protein with no annotated features. So
#' an isoform accession with no features gives `no_data`, and `detail` names
#' the canonical accession. Positions there are in the canonical sequence.
#'
#' @inheritParams uniprot_diseases
#' @param types Feature types to request. Defaults to the set that helps when
#'   placing a variant in a protein's architecture.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [uniprot_parse_features()]. `no_data` for an isoform accession the
#'   Proteins API returns no features for.
#'
#' @references
#' Nightingale et al. (2017). The Proteins API: accessing key integrated
#' protein and genome information. Nucleic Acids Research 45(W1), W539-W544.
#' \doi{10.1093/nar/gkx237}
#'
#' The data it serves is UniProt's. The UniProt Consortium (2025). UniProt:
#' the Universal Protein Knowledgebase in 2025. Nucleic Acids Research 53(D1),
#' D609-D617. \doi{10.1093/nar/gkae1010}
#'
#' Service documentation: <https://www.ebi.ac.uk/proteins/api/doc/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(uniprot_features("P15056"))
#' }
#'
#' @export
uniprot_features <- function(
  accession,
  types = UNIPROT_FEATURE_TYPES,
  ...
) {
  cleaned <- clean_accession(accession)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "EBI Proteins",
      detail = "no usable UniProt accession was supplied"
    ))
  }
  res <- biohttp::get_json(
    PROTEINS_URL,
    path = paste0("features/", cleaned),
    query = list(types = paste(types, collapse = ",")),
    source = "EBI Proteins",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- uniprot_parse_features(res$data)
  if (nrow(parsed) == 0 && uniprot_is_isoform(cleaned)) {
    return(biohttp::status_no_data(
      source = "EBI Proteins",
      http = res$http,
      detail = paste0(
        "The Proteins API returned no features of these types for the ",
        "isoform accession ",
        cleaned,
        ". It lists them on the canonical accession, ",
        uniprot_canonical(cleaned),
        "."
      )
    ))
  }
  biohttp::status_ok(data = parsed, source = "EBI Proteins", http = res$http)
}
