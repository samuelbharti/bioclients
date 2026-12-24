# ProtVar (EBI): protein-level context at a residue.
#
# ProtVar has two per-position endpoints, both keyed by UniProt accession plus
# protein position: /function/{acc}/{pos} and /population/{acc}/{pos}. Each has
# its own entry point, because a caller often wants only one of them.
#
# Endpoint: https://www.ebi.ac.uk/ProtVar/api

PROTVAR_URL <- "https://www.ebi.ac.uk/ProtVar/api"

#' Pull a residue position out of a protein-change string
#'
#' Needs no network. Accepts the several forms these arrive in: `"R175H"`,
#' `"p.Arg175His"`, `"Arg175His"`, or a bare `"175"`.
#'
#' The change can have an accession in front of it, as in
#' `"ENSP00000269305.4:p.Arg175His"` or `"NP_000537.3:p.(Arg175His)"`. The
#' position is the first number after the first `p.` that starts a word. With
#' no `p.` it is the first number after the last colon, and with no colon the
#' first number in the string. The digits of an accession in front of the
#' colon are not read as the position.
#'
#' A description with no `p.` that is a change on a transcript, a chromosome
#' or an RNA has no residue: `"NM_000546.6:c.524G>A"` or `"TP53 c.524G>A"`,
#' and the same for `n.`, `g.`, `m.` and `r.`. The result for it is `NA`.
#'
#' @param variant A protein-change string.
#'
#' @return An integer position. `NULL` when there is no number in the change,
#'   and `NA` for a description that is not a protein change.
#'
#' @inherit protvar_function references
#'
#' @examples
#' protvar_position("p.Arg175His")
#' protvar_position("R175H")
#' protvar_position("ENSP00000269305.4:p.Arg175His")
#' protvar_position("NM_000546.6:c.524G>A")
#' protvar_position("no digits here")
#'
#' @export
protvar_position <- function(variant) {
  if (biohttp::is_blank(variant)) {
    return(NULL)
  }
  change <- as.character(variant)
  # An accession in front of the change has digits of its own, the 269305 of
  # ENSP00000269305.4:p.Arg175His, so only the change is searched. The protein
  # prefix is the first p. that starts a word. The p. of Hsp.70 is inside a
  # name, and a second change can follow the first.
  if (grepl("\\bp\\.", change, perl = TRUE)) {
    change <- sub("^.*?\\bp\\.", "", change, perl = TRUE)
  } else if (grepl("\\b[cgmnr]\\.", change, perl = TRUE)) {
    # A change on a transcript, a chromosome or an RNA is numbered in bases,
    # so it has no residue number. The prefix starts a word anywhere in the
    # text: NM_000546.6:c.524G>A and TP53 c.524G>A.
    return(NA_integer_)
  } else {
    change <- sub("^.*:", "", change)
  }
  found <- regmatches(change, regexpr("\\d+", change))
  if (length(found) == 0 || !nzchar(found)) {
    return(NULL)
  }
  as.integer(found)
}

#' Strip inline citations out of a UniProt function comment
#'
#' Needs no network.
#'
#' UniProt FUNCTION comments carry their evidence inline, as
#' `(PubMed:11025664, PubMed:12524540, ...)`. For a well-studied protein the
#' citations run longer than the prose they support. This drops the citation
#' groups and tidies the punctuation left behind, while keeping non-citation
#' parentheticals such as `(By similarity)`.
#'
#' @param text A function comment.
#'
#' @return The text with citation groups removed.
#'
#' @inherit protvar_function references
#'
#' @examples
#' protvar_strip_citations("Induces arrest (PubMed:11025664, PubMed:12524540).")
#' protvar_strip_citations("Binds DNA (By similarity).")
#'
#' @export
protvar_strip_citations <- function(text) {
  if (biohttp::is_blank(text)) {
    return(text)
  }
  ref <- "(?:PubMed:\\d+|Ref\\.\\s*\\d+|ECO:[0-9|.A-Za-z:-]+)"
  out <- as.character(text)
  # Parentheticals that are nothing but citations.
  out <- gsub(
    sprintf("\\s*\\(%s(?:\\s*[,;]\\s*%s)*\\)", ref, ref),
    "",
    out,
    perl = TRUE
  )
  # Citations mixed into a parenthetical that also says something else.
  out <- gsub(sprintf("\\s*[,;]?\\s*%s", ref), "", out, perl = TRUE)
  # Tidy what is left: empty brackets, space before punctuation, doubled spaces.
  out <- gsub("\\(\\s*[,;]*\\s*\\)", "", out, perl = TRUE)
  out <- gsub("\\s+([.,;:])", "\\1", out, perl = TRUE)
  out <- gsub("\\s{2,}", " ", out, perl = TRUE)
  trimws(out)
}

#' Turn a ProtVar function response into its text
#'
#' Needs no network. Returns the first `FUNCTION` comment, with citations
#' stripped.
#'
#' @param body A parsed ProtVar `/function` response.
#'
#' @return A single string, or `NA_character_` when there is no function comment.
#'
#' @inherit protvar_function references
#'
#' @examples
#' body <- list(comments = list(list(
#'   type = "FUNCTION",
#'   text = list(list(value = "Induces arrest (PubMed:11025664)."))
#' )))
#' protvar_parse_function(body)
#'
#' @export
protvar_parse_function <- function(body) {
  comments <- biohttp::pluck_at(body, "comments")
  if (is.null(comments)) {
    return(NA_character_)
  }
  for (comment in comments) {
    if (!identical(biohttp::pluck_at(comment, "type"), "FUNCTION")) {
      next
    }
    text <- biohttp::pluck_at(comment, "text")
    if (!is.null(text) && length(text) > 0) {
      return(protvar_strip_citations(chr_at(text[[1]], "value")))
    }
  }
  NA_character_
}

#' Turn a ProtVar population response into a table
#'
#' Needs no network. Lists the known variants at the residue.
#'
#' @section Sources are deduplicated:
#' A variant carries one cross-reference per supporting record, so the same
#' source name can recur many times for a single change. Reporting them raw
#' makes a single database look like corroboration from several.
#'
#' @param body A parsed ProtVar `/population` response.
#'
#' @return A tibble of `change` and `sources`, where `sources` is a
#'   comma-separated list of distinct source names. `NULL` when there are no
#'   variants.
#'
#' @inherit protvar_function references
#'
#' @examples
#' body <- list(variants = list(list(
#'   alternativeSequence = "Cys",
#'   xrefs = list(list(name = "NCI-TCGA"), list(name = "NCI-TCGA"))
#' )))
#' protvar_parse_population(body)
#'
#' @export
protvar_parse_population <- function(body) {
  variants <- biohttp::pluck_at(body, "variants")
  if (is.null(variants) || length(variants) == 0) {
    return(NULL)
  }
  change <- col_chr(variants, "alternativeSequence")
  sources <- vapply(
    variants,
    function(variant) {
      xrefs <- biohttp::pluck_at(variant, "xrefs")
      if (is.null(xrefs) || length(xrefs) == 0) {
        return(NA_character_)
      }
      names <- unique(col_chr(xrefs, "name"))
      names <- names[!is.na(names)]
      if (length(names) == 0) NA_character_ else paste(names, collapse = ", ")
    },
    character(1)
  )
  out <- tibble::tibble(change = change, sources = sources)
  out <- out[!is.na(out$change), , drop = FALSE]
  if (nrow(out) == 0) {
    return(NULL)
  }
  out
}

# Both entry points are the same GET with a different path prefix.
protvar_get <- function(endpoint, accession, position, ...) {
  cleaned <- clean_accession(accession)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "ProtVar",
      detail = "no usable UniProt accession was supplied"
    ))
  }
  # ProtVar keys both endpoints by the canonical accession. For an isoform,
  # P04637-2, /function answers HTTP 404, and /population answers HTTP 200 with
  # an empty variant list, which reads as a residue with no known variant.
  if (grepl("-", cleaned, fixed = TRUE)) {
    return(biohttp::status_no_data(
      source = "ProtVar",
      detail = paste0(
        "ProtVar has no data for the isoform ",
        cleaned,
        ". It takes the canonical accession, ",
        sub("-.*$", "", cleaned),
        ", and a position on the canonical sequence"
      )
    ))
  }
  pos <- suppressWarnings(as.integer(position))
  # Residues are numbered from 1. ProtVar answers position 0 like any other.
  if (length(pos) != 1L || is.na(pos) || pos < 1L) {
    return(biohttp::status_no_data(
      source = "ProtVar",
      detail = "no usable protein position was supplied"
    ))
  }
  biohttp::get_json(
    PROTVAR_URL,
    path = paste0(endpoint, "/", cleaned, "/", pos),
    source = "ProtVar",
    ...
  )
}

# The reason the position of a /function response is past the end, or NULL.
#
# ProtVar sends the function of the protein for any position, with the
# position it was asked for and the length of the sequence.
protvar_past_end <- function(body) {
  position <- suppressWarnings(as.integer(num_at(body, "position")))
  residues <- suppressWarnings(as.integer(
    biohttp::pluck_at(body, "sequence", "length", default = NA)
  ))
  if (is.na(position) || is.na(residues) || position <= residues) {
    return(NULL)
  }
  paste0(
    "position ",
    position,
    " is past the end of ",
    chr_at(body, "accession"),
    ", which has ",
    residues,
    " residues"
  )
}

#' Functional context for a residue
#'
#' The text is the function of the whole protein, so it is the same for every
#' residue. A position past the end of the sequence is `no_data`, and `detail`
#' gives the length of the protein.
#'
#' @section Isoforms:
#' ProtVar takes the canonical accession only. An isoform accession such as
#' `"P04637-2"` is `no_data`, and `detail` names the canonical accession. The
#' position then has to be one on the canonical sequence.
#'
#' @param accession A canonical UniProt accession, for example `"P04637"`.
#' @param position A protein position, 1 or more. Use [protvar_position()] to
#'   get one out of a protein-change string.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a single string. See
#'   [protvar_parse_function()].
#'
#' @references
#' Stephenson et al. (2024). ProtVar: mapping and contextualizing human
#' missense variation. Nucleic Acids Research 52(W1), W140-W147.
#' \doi{10.1093/nar/gkae413}
#'
#' Service documentation: <https://www.ebi.ac.uk/ProtVar/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(protvar_function("P04637", 175))
#' }
#'
#' @export
protvar_function <- function(accession, position, ...) {
  res <- protvar_get("function", accession, position, ...)
  if (!isTRUE(res$ok)) {
    return(res)
  }
  past_end <- protvar_past_end(res$data)
  if (!is.null(past_end)) {
    return(biohttp::status_no_data(
      source = "ProtVar",
      http = res$http,
      detail = past_end
    ))
  }
  parsed <- protvar_parse_function(res$data)
  if (is.na(parsed)) {
    return(biohttp::status_no_data(
      source = "ProtVar",
      http = res$http,
      detail = "ProtVar returned no function comment for this residue"
    ))
  }
  biohttp::status_ok(data = parsed, source = "ProtVar", http = res$http)
}

#' Known variants at a residue
#'
#' The response does not hold the length of the protein, so a position past
#' the end is `no_data` with the same `detail` as a residue with no known
#' variant. The position after the last residue is the stop codon, and ProtVar
#' lists the stop-lost variants there.
#'
#' @inheritSection protvar_function Isoforms
#'
#' @inheritParams protvar_function
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [protvar_parse_population()].
#'
#' @inherit protvar_function references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(protvar_population("P04637", 175))
#' }
#'
#' @export
protvar_population <- function(accession, position, ...) {
  res <- protvar_get("population", accession, position, ...)
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- protvar_parse_population(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "ProtVar",
      http = res$http,
      detail = "ProtVar lists no variants at this residue"
    ))
  }
  biohttp::status_ok(data = parsed, source = "ProtVar", http = res$http)
}
