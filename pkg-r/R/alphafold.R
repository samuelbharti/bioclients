# AlphaFold DB: predicted protein structure.
#
# Endpoint: https://alphafold.ebi.ac.uk/api/prediction

ALPHAFOLD_URL <- "https://alphafold.ebi.ac.uk/api/prediction"
ALPHAFOLD_WEB <- "https://alphafold.ebi.ac.uk/entry"

# The record of one accession, or NULL when no record is for it.
#
# The API sends one record per isoform that has a model, and the canonical
# sequence is among them only when it has a model of its own. P21359 (NF1, 2839
# residues) has none, and its records are the isoforms P21359-5, P21359-4 and
# P21359-3. The first record is the isoform's model in that case.
#
# A record with no uniprotAccession cannot be matched, so the first record is
# returned when none carries one or when no accession was asked for.
alphafold_pick_record <- function(records, accession) {
  model_accessions <- toupper(col_chr(records, "uniprotAccession"))
  asked <- toupper(as.character(accession))
  if (length(asked) != 1 || is.na(asked) || all(is.na(model_accessions))) {
    return(records[[1]])
  }
  hit <- which(model_accessions == asked)
  if (length(hit) == 0) {
    return(NULL)
  }
  records[[hit[1]]]
}

# The number of residues in the modelled sequence. Read from the sequence, or
# from the residue range when a record carries no sequence.
alphafold_sequence_length <- function(entry) {
  sequence <- chr_at(entry, "sequence")
  if (!is.na(sequence) && nzchar(sequence)) {
    return(as.numeric(nchar(sequence)))
  }
  num_at(entry, "sequenceEnd") - num_at(entry, "sequenceStart") + 1
}

#' Turn an AlphaFold prediction response into a table
#'
#' Needs no network.
#'
#' @section The array of records:
#' The API returns a JSON array of model records, not an object, even for a
#' single accession. Reading it as an object yields `NULL` for every field while
#' looking like a successful parse. This handles either shape.
#'
#' @section One record per isoform:
#' A canonical accession is answered with one record for each isoform that has
#' a model. The canonical sequence is among them only when it has a model too.
#' The record whose `uniprotAccession` equals `accession` is the one returned,
#' so `"P04637"` gives the canonical model and `"P04637-2"` the model of that
#' isoform. When no record is for `accession` the result is `NULL`. An
#' isoform's model is not returned under the canonical accession.
#'
#' @param body A parsed AlphaFold prediction response.
#' @param accession The UniProt accession that was queried.
#'
#' @return A one-row tibble of `accession`, `pdb_url`, `cif_url`, `version`,
#'   `mean_plddt`, `source_url`, `uniprot_accession`, and `sequence_length`.
#'   `uniprot_accession` is the accession the model was built for, and
#'   `sequence_length` is the number of residues in the modelled sequence.
#'   `NULL` when there is no model for `accession`.
#'
#' @inherit alphafold_model references
#'
#' @examples
#' body <- list(list(
#'   pdbUrl = "https://alphafold.ebi.ac.uk/files/AF-P15056-F1-model_v6.pdb",
#'   latestVersion = 6, globalMetricValue = 66.38
#' ))
#' alphafold_parse_model(body, "P15056")
#'
#' @export
alphafold_parse_model <- function(body, accession = NA_character_) {
  # An unnamed list is the array shape; a named one is already the record.
  records <- if (is.list(body) && length(body) >= 1 && is.null(names(body))) {
    body
  } else {
    list(body)
  }
  entry <- alphafold_pick_record(records, accession)
  pdb_url <- biohttp::pluck_at(entry, "pdbUrl")
  if (biohttp::is_blank(pdb_url)) {
    return(NULL)
  }
  tibble::tibble(
    accession = as.character(accession),
    pdb_url = as.character(pdb_url),
    cif_url = chr_at(entry, "cifUrl"),
    version = num_at(entry, "latestVersion"),
    # AlphaFold's global metric is mean pLDDT, 0-100. Higher is more confident.
    mean_plddt = num_at(entry, "globalMetricValue"),
    source_url = paste0(ALPHAFOLD_WEB, "/", accession),
    uniprot_accession = chr_at(entry, "uniprotAccession"),
    sequence_length = alphafold_sequence_length(entry)
  )
}

# The accessions of the models in a response, in the order sent.
alphafold_model_accessions <- function(body) {
  if (!is.list(body) || length(body) == 0 || !is.null(names(body))) {
    return(character())
  }
  accessions <- col_chr(body, "uniprotAccession")
  unique(accessions[!is.na(accessions) & nzchar(accessions)])
}

#' The predicted structure for a UniProt accession
#'
#' Fetches metadata only, so checking whether a model exists, and how confident
#' it is, does not download a multi-megabyte structure file. Use `pdb_url` from
#' the result when something needs the coordinates.
#'
#' The model returned is the one built for the accession asked for. A
#' canonical accession such as `"P04637"` returns the model of the canonical
#' sequence, and an isoform accession such as `"P04637-2"` returns the model of
#' that isoform.
#'
#' Some long proteins have a model for a few shorter isoforms and none for the
#' canonical sequence, NF1 (`"P21359"`) and DMD (`"P11532"`) for example. The
#' canonical accession is then `no_data`, and `detail` names the isoforms that
#' have a model.
#'
#' @param accession A UniProt accession, for example `"P15056"`, or an isoform
#'   accession, for example `"P21359-5"`.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a one-row tibble. See
#'   [alphafold_parse_model()].
#'
#' @references
#' Varadi et al. (2024). AlphaFold Protein Structure Database in 2024:
#' providing structure coverage for over 214 million protein sequences.
#' Nucleic Acids Research 52(D1), D368-D375. \doi{10.1093/nar/gkad1011}
#'
#' Service documentation: <https://alphafold.ebi.ac.uk/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(alphafold_model("P15056"))
#' }
#'
#' @export
alphafold_model <- function(accession, ...) {
  cleaned <- clean_accession(accession)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "AlphaFold",
      detail = "no usable UniProt accession was supplied"
    ))
  }
  res <- biohttp::get_json(
    ALPHAFOLD_URL,
    path = cleaned,
    source = "AlphaFold",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- alphafold_parse_model(res$data, cleaned)
  if (is.null(parsed)) {
    detail <- paste0("no AlphaFold model for ", cleaned)
    isoforms <- alphafold_model_accessions(res$data)
    if (length(isoforms) > 0) {
      detail <- paste0(
        detail,
        ". Isoforms with a model: ",
        paste(isoforms, collapse = ", ")
      )
    }
    return(biohttp::status_no_data(
      source = "AlphaFold",
      http = res$http,
      detail = detail
    ))
  }
  biohttp::status_ok(data = parsed, source = "AlphaFold", http = res$http)
}
