# VariantValidator: HGVS validation and normalization.
#
# Ported from a sibling app's api_variantvalidator.R.
#
# Used as an independent second opinion on an HGVS string. Its validation
# warnings are the real rejection reasons, so they are returned instead of
# collapsed into a pass/fail.
#
# Single-variant endpoint, throttled to the documented 4 per second, so this is a
# targeted check on the rows that need one instead of a bulk pass.
#
# Endpoint: https://rest.variantvalidator.org

VARIANTVALIDATOR_URL <- "https://rest.variantvalidator.org"

# The documented rate, supplied as the default.
VARIANTVALIDATOR_THROTTLE <- list(capacity = 4, fill_time_s = 1)

#' Turn a VariantValidator response into a table
#'
#' Pure.
#'
#' @section The response is keyed by the answer, not by a fixed name:
#' VariantValidator returns an object whose key is the **normalized** variant,
#' which is not known before the call. `flag` and `metadata` are the only fixed
#' keys, so the record is found by removing those instead of by looking up a
#' name. A parser expecting a fixed key finds nothing.
#'
#' @section A rejected variant is not resolved:
#' When VariantValidator rejects a variant, for example for a wrong reference
#' base, it answers HTTP 200 with `flag` set to `"warning"` or `"error"`, and
#' keys the record `validation_warning_1` instead of a variant. That row has
#' `resolved = FALSE` and `normalized = NA`, and `warnings` says why.
#'
#' @param body A parsed VariantValidator response.
#' @param submitted The HGVS string that was sent.
#'
#' @return A one-row tibble of `resolved`, `submitted`, `normalized`, `gene`,
#'   `protein`, `chrom`, `pos`, `ref`, `alt`, and `warnings`, where `warnings` is
#'   a list column. `NULL` when there is no record at all.
#'
#' @inherit variantvalidator_normalize references
#'
#' @examples
#' body <- list(
#'   flag = "gene_variant",
#'   metadata = list(),
#'   `NM_000546.6:c.215C>G` = list(gene_symbol = "TP53")
#' )
#' variantvalidator_parse(body, "NM_000546.6:c.215C>G")
#'
#' @export
variantvalidator_parse <- function(body, submitted = NA_character_) {
  keys <- setdiff(names(body), c("flag", "metadata"))
  if (length(keys) == 0) {
    return(NULL)
  }
  record <- body[[keys[1]]]
  vcf <- biohttp::pluck_at(
    record,
    "primary_assembly_loci",
    "grch38",
    "vcf",
    default = list()
  )
  # A rejection still comes back as HTTP 200, keyed validation_warning_1.
  rejected <- chr_at(body, "flag") %in%
    c("warning", "error") ||
    grepl("^validation_warning", keys[1])
  tibble::tibble(
    resolved = !rejected,
    submitted = as.character(
      submitted %||% record$submitted_variant %||% keys[1]
    ),
    normalized = if (rejected) NA_character_ else keys[1],
    gene = as.character(record$gene_symbol %||% NA_character_),
    protein = as.character(
      biohttp::pluck_at(
        record,
        "hgvs_predicted_protein_consequence",
        "tlr",
        default = NA_character_
      )
    ),
    chrom = sub(
      "^chr",
      "",
      as.character(vcf$chr %||% NA_character_),
      ignore.case = TRUE
    ),
    pos = suppressWarnings(as.integer(vcf$pos %||% NA)),
    ref = as.character(vcf$ref %||% NA_character_),
    alt = as.character(vcf$alt %||% NA_character_),
    # A list column, because the warnings are the useful part and joining them
    # into one string would make them unreadable.
    warnings = list(as.character(
      unlist(record$validation_warnings %||% list())
    ))
  )
}

#' Validate and normalize one HGVS variant
#'
#' The HGVS string is percent-encoded before it goes into the URL path, so
#' characters like `?`, `(` and `*` reach VariantValidator intact.
#'
#' @param hgvs One HGVS transcript variant. More than one value is an error.
#' @param build A genome build.
#' @param throttle A throttle spec. Defaults to the documented 4 per second.
#' @param ... Passed to [biohttp::get_json()].
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [variantvalidator_parse()].
#'
#' @references
#' Freeman et al. (2018). VariantValidator: accurate validation, mapping,
#' and formatting of sequence variation descriptions. Human Mutation 39(1),
#' 61-68. \doi{10.1002/humu.23348}
#'
#' Service documentation: <https://variantvalidator.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(variantvalidator_normalize("NM_000546.6:c.215C>G"))
#' }
#'
#' @export
variantvalidator_normalize <- function(
  hgvs,
  build = "GRCh38",
  throttle = VARIANTVALIDATOR_THROTTLE,
  ...
) {
  check_one_value(hgvs, quote(hgvs), "hgvs", "Call this once per variant.")
  if (biohttp::is_blank(hgvs)) {
    return(biohttp::status_no_data(
      source = "VariantValidator",
      detail = "no HGVS string was supplied"
    ))
  }
  res <- biohttp::get_json(
    VARIANTVALIDATOR_URL,
    # The HGVS string is percent-encoded, because it goes into the path. Sent
    # as is, the ? in an uncertain range like c.(?_-1)_(*1_?)del ends the path
    # there, and the rest is read as a query string.
    path = paste(
      "VariantValidator",
      "variantvalidator",
      build,
      utils::URLencode(as.character(hgvs), reserved = TRUE),
      "all",
      sep = "/"
    ),
    query = list(`content-type` = "application/json"),
    source = "VariantValidator",
    timeout = 30,
    throttle = throttle,
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- variantvalidator_parse(res$data, hgvs)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "VariantValidator",
      http = res$http,
      detail = paste0("VariantValidator returned no record for ", hgvs)
    ))
  }
  biohttp::status_ok(
    data = parsed,
    source = "VariantValidator",
    http = res$http
  )
}
