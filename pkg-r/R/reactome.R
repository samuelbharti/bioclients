# Reactome: the curated pathways a gene participates in.
#
# The client asks the mapping route, data/mapping/<resource>/<id>/pathways. The
# resource names the database the identifier comes from.
#
# A gene symbol is asked from the GeneCards resource. Reactome holds no HGNC
# cross-references, so data/mapping/HGNC answers 404 for every symbol. The
# GeneCards cross-reference of a protein is the approved symbol and nothing
# else. The UniProt resource answers a symbol too, but it also matches older
# gene names, so a name that two genes have carried returns the pathways of
# both.
#
# Reactome answers with a top-level JSON array, not an object wrapping one. A
# parser reaching for a `results` or `pathways` key finds nothing and reports
# every gene as having no pathways.
#
# Endpoint: https://reactome.org/ContentService

REACTOME_URL <- "https://reactome.org/ContentService"
REACTOME_WEB <- "https://reactome.org/content/detail"

#' Turn a Reactome pathway array into a table
#'
#' Needs no network.
#'
#' @param body A parsed Reactome pathways response, which is a bare array.
#'
#' @return A tibble of `pathway_id`, `name`, `in_disease`, and `source_url`, one
#'   row per pathway. `NULL` when the gene has none.
#'
#' @inherit reactome_pathways references
#'
#' @examples
#' body <- list(list(
#'   stId = "R-HSA-5658442",
#'   displayName = "Regulation of RAS by GAPs",
#'   isInDisease = FALSE
#' ))
#' reactome_parse_pathways(body)
#'
#' @export
reactome_parse_pathways <- function(body) {
  if (is.null(body) || length(body) == 0) {
    return(NULL)
  }
  pathway_id <- col_chr(body, "stId")
  keep <- !is.na(pathway_id) & nzchar(pathway_id)
  if (!any(keep)) {
    return(NULL)
  }
  records <- body[keep]
  # Subset once, outside tibble(). Inside it, `pathway_id` names the column
  # just built, so pathway_id[keep] there would subset the kept ids a second
  # time.
  kept <- pathway_id[keep]
  tibble::tibble(
    pathway_id = kept,
    name = trimws(col_chr(records, "displayName")),
    # Reactome's own flag for a pathway that represents disease biology. It is
    # a property of the pathway, not a judgement about this gene.
    in_disease = vapply(
      records,
      function(rec) {
        isTRUE(biohttp::pluck_at(rec, "isInDisease", default = FALSE))
      },
      logical(1)
    ),
    source_url = paste0(REACTOME_WEB, "/", kept)
  )
}

# A UniProt entry accession, in the form UniProt documents.
REACTOME_ACCESSION <- paste0(
  "^([OPQ][0-9][A-Z0-9]{3}[0-9]|",
  "[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)

# The `detail` of an answer from the UniProt mapping. B3GNT1 is an older name
# of both B3GNT2 and B4GAT1, and the UniProt mapping returns the pathways of
# the two together.
REACTOME_UNIPROT_DETAIL <- paste0(
  "Found through Reactome's UniProt mapping, which matches a UniProt",
  " accession and also older gene names. For an older gene name the pathways",
  " can belong to more than one gene"
)

# The mapping routes to ask for one identifier, in order. Each is a resource
# name and the identifier as that resource writes it.
#
# The mapping matches the exact text. It is case-sensitive, and it knows no
# version of an Ensembl id and no isoform of a UniProt accession, so those are
# dropped here. C2orf49 is a gene and C2ORF49 is a 404, so a symbol goes out as
# it was written. The second try is the symbol in upper case, or with a
# lower-case "orf" for an open reading frame symbol, because other sources
# write C2ORF49. Some of those symbols end in a letter, CXorf49B for example,
# and that letter is upper case.
#
# A symbol is asked before an accession because some symbols fit the accession
# pattern, P2RY12 and B3GAT3 for example.
reactome_routes <- function(id) {
  if (grepl("^ENS[A-Z]*G[0-9]+(\\.[0-9]+)?$", id, ignore.case = TRUE)) {
    return(list(c("ENSEMBL", sub("\\.[0-9]+$", "", toupper(id)))))
  }
  if (grepl("^[0-9]+$", id)) {
    # The space in the resource name is written as it goes into the path.
    return(list(c("NCBI%20Gene", id)))
  }
  routes <- list(c("GeneCards", id))
  approved <- toupper(id)
  if (grepl("^C[0-9XY]+ORF[0-9]+[A-Z]?$", approved)) {
    approved <- sub("ORF", "orf", approved, fixed = TRUE)
  }
  if (!identical(approved, id)) {
    routes <- c(routes, list(c("GeneCards", approved)))
  }
  accession <- sub("[-.][0-9]+$", "", toupper(id))
  if (grepl(REACTOME_ACCESSION, accession)) {
    routes <- c(routes, list(c("UniProt", accession)))
  }
  routes
}

#' Reactome pathways for a gene
#'
#' @section Identifiers:
#' Reactome maps an identifier through the database it comes from, and each
#' kind of identifier is asked from its own database:
#'
#' * a gene symbol from the GeneCards cross-reference, which holds the approved
#'   symbol of a human gene,
#' * a UniProt accession from UniProt, without its isoform suffix,
#' * an Ensembl gene id from Ensembl, without its version,
#' * an Entrez gene id from NCBI Gene.
#'
#' The match is exact and case-sensitive, and HGNC writes a symbol in upper
#' case, with a lower-case `orf` in an open reading frame symbol such as
#' `"C2orf49"`. A symbol that finds nothing as it was written is asked once
#' more in that form, so `"nf1"` finds NF1, and `"C2ORF49"` and `"c2orf49"`
#' find C2orf49.
#'
#' An older name of a gene, such as `"MLL"` for KMT2A, finds nothing. The
#' exception is an older name that has the shape of a UniProt accession, such
#' as `"B3GNT1"`. It is asked from the UniProt mapping, which matches older
#' gene names as well as accessions, and it can return the pathways of more
#' than one gene. Every answer from the UniProt mapping says so in `detail`.
#'
#' The answer for a gene and for its protein can differ. An Ensembl gene id can
#' return a pathway that the UniProt accession of the same gene does not.
#'
#' Reactome answers 404 both for a gene with no pathways and for an identifier
#' it does not know. Both are `no_data`.
#'
#' @param symbol A gene symbol, for example `"NF1"`. A UniProt accession
#'   (`"P21359"`), an Ensembl gene id (`"ENSG00000196712"`) or an Entrez gene id
#'   (`"4763"`) is also accepted.
#' @param species The NCBI taxon id of the pathways. Defaults to human. A gene
#'   symbol finds human genes only.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [reactome_parse_pathways()].
#'
#' @references
#' Milacic et al. (2024). The Reactome Pathway Knowledgebase 2024.
#' Nucleic Acids Research 52(D1), D672-D678. \doi{10.1093/nar/gkad1025}
#'
#' Service documentation: <https://reactome.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(reactome_pathways("NF1"))
#' }
#'
#' @export
reactome_pathways <- function(symbol, species = 9606, ...) {
  cleaned <- clean_symbol(symbol)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "Reactome",
      detail = "no usable gene symbol was supplied"
    ))
  }
  http <- NA_integer_
  for (route in reactome_routes(cleaned)) {
    res <- biohttp::get_json(
      REACTOME_URL,
      path = paste0("data/mapping/", route[1], "/", route[2], "/pathways"),
      query = list(species = species),
      source = "Reactome",
      ...
    )
    http <- res$http
    # A 404 means this route has nothing for the identifier, so the next route
    # is asked. Any other failure ends the call, because the answer is unknown.
    if (identical(res$http, 404L)) {
      next
    }
    if (!isTRUE(res$ok)) {
      return(res)
    }
    parsed <- reactome_parse_pathways(res$data)
    if (is.null(parsed)) {
      next
    }
    if (identical(route[1], "UniProt")) {
      # The answer does not show whether an accession or a gene name matched.
      return(biohttp::envelope(
        "ok",
        data = parsed,
        source = "Reactome",
        http = res$http,
        detail = REACTOME_UNIPROT_DETAIL
      ))
    }
    return(biohttp::status_ok(
      data = parsed,
      source = "Reactome",
      http = res$http
    ))
  }
  # Reactome answers 404 for a gene it has no pathways for and for an
  # identifier it does not know. The source has nothing either way, so it is
  # no_data and not an error.
  biohttp::status_no_data(
    source = "Reactome",
    http = http,
    detail = paste0(
      "Reactome has no pathways for ",
      cleaned,
      ", or does not know that identifier"
    )
  )
}
