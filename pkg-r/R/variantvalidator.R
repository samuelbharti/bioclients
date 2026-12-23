# VariantValidator: HGVS validation and normalization.
#
# VariantValidator gives an independent second opinion on an HGVS string. Its
# validation warnings are the rejection reasons, so they are returned as a list
# and not collapsed into a pass/fail.
#
# The endpoint takes one variant per request and is throttled to the documented
# 4 per second, so it suits a check on the rows that need one, not a bulk pass.
#
# Endpoint: https://rest.variantvalidator.org

VARIANTVALIDATOR_URL <- "https://rest.variantvalidator.org"

# The documented rate, supplied as the default.
VARIANTVALIDATOR_THROTTLE <- list(capacity = 4, fill_time_s = 1)

# The builds VariantValidator takes, keyed the way a record keys its loci.
VARIANTVALIDATOR_BUILDS <- c(
  grch37 = "GRCh37",
  grch38 = "GRCh38",
  hg19 = "hg19",
  hg38 = "hg38"
)

# The VCF locus of one record, on the build of the request.
#
# A record holds the locus on every build, under grch37, grch38, hg19 and hg38,
# and names the build of the request in selected_assembly. A build
# VariantValidator does not know is echoed back as it was sent. The variant is
# then mapped on GRCh38, and a warning says so, so GRCh38 is read for it.
variantvalidator_locus <- function(record) {
  asked <- tolower(as.character(record$selected_assembly %||% ""))
  key <- if (asked %in% names(VARIANTVALIDATOR_BUILDS)) asked else "grch38"
  locus <- biohttp::pluck_at(
    record,
    "primary_assembly_loci",
    key,
    default = list()
  )
  vcf <- locus$vcf %||% list()
  list(
    assembly = if (length(vcf) == 0) {
      NA_character_
    } else {
      VARIANTVALIDATOR_BUILDS[[key]]
    },
    genomic = as.character(locus$hgvs_genomic_description %||% NA_character_),
    chrom = sub(
      "^chr",
      "",
      as.character(vcf$chr %||% NA_character_),
      ignore.case = TRUE
    ),
    pos = suppressWarnings(as.integer(vcf$pos %||% NA)),
    ref = as.character(vcf$ref %||% NA_character_),
    alt = as.character(vcf$alt %||% NA_character_)
  )
}

# One record of a response as a one-row tibble.
variantvalidator_row <- function(body, key, submitted) {
  record <- body[[key]]
  locus <- variantvalidator_locus(record)
  # A rejection comes back as HTTP 200, keyed validation_warning_1.
  rejected <- chr_at(body, "flag") %in%
    c("warning", "error") ||
    grepl("^validation_warning", key)
  # A variant in no gene is keyed intergenic_variant_1, and a mitochondrial
  # one mitochondrial_variant_1. Neither key is a variant, so the genomic
  # description is the normalized form of such a record.
  normalized <- if (rejected) {
    NA_character_
  } else if (grepl(":", key, fixed = TRUE)) {
    key
  } else {
    locus$genomic
  }
  tibble::tibble(
    resolved = !rejected,
    submitted = as.character(
      submitted %||% record$submitted_variant %||% key
    ),
    normalized = normalized,
    gene = as.character(record$gene_symbol %||% NA_character_),
    protein = as.character(
      biohttp::pluck_at(
        record,
        "hgvs_predicted_protein_consequence",
        "tlr",
        default = NA_character_
      )
    ),
    assembly = locus$assembly,
    chrom = locus$chrom,
    pos = locus$pos,
    ref = locus$ref,
    alt = locus$alt,
    # The warnings are a list column, because joining them into one string
    # would make them hard to read.
    warnings = list(as.character(
      unlist(record$validation_warnings %||% list())
    ))
  )
}

#' Turn a VariantValidator response into a table
#'
#' Needs no network.
#'
#' @section Response keys:
#' VariantValidator returns an object whose key is the normalized variant,
#' which is not known before the call. `flag` and `metadata` are the only fixed
#' keys, so the record is found by removing those instead of by looking up a
#' name. A parser expecting a fixed key finds nothing.
#'
#' @section One row per record:
#' A transcript description gives one record, so one row. A genomic
#' description gives one record per gene at the position, each on the MANE
#' Select transcript of its gene, and each record is a row. A variant in no
#' gene is one row with an empty `gene`, and its `normalized` is the genomic
#' description.
#'
#' @section The locus follows the build:
#' A record holds the locus on GRCh37 and on GRCh38. `chrom`, `pos`, `ref` and
#' `alt` are the VCF values on the build the request named, and `assembly`
#' names that build: `"GRCh38"`, `"GRCh37"`, `"hg38"` or `"hg19"`. When
#' VariantValidator does not know the build it maps the variant on GRCh38 and
#' adds a warning, and `assembly` is then `"GRCh38"`. `assembly` is `NA` on a
#' row with no locus.
#'
#' @section Rejected variants:
#' When VariantValidator rejects a variant, for example for a wrong reference
#' base, it answers HTTP 200 with `flag` set to `"warning"` or `"error"`, and
#' keys the record `validation_warning_1` instead of a variant. That row has
#' `resolved = FALSE` and `normalized = NA`, and `warnings` says why.
#'
#' @param body A parsed VariantValidator response.
#' @param submitted The HGVS string that was sent.
#'
#' @return A tibble with one row per record, of `resolved`, `submitted`,
#'   `normalized`, `gene`, `protein`, `assembly`, `chrom`, `pos`, `ref`, `alt`,
#'   and `warnings`, where `warnings` is a list column. `NULL` when there is no
#'   record at all.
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
  rows <- lapply(keys, function(key) {
    variantvalidator_row(body, key, submitted)
  })
  tibble::as_tibble(do.call(rbind, rows))
}

# The transcripts to ask for.
#
# VariantValidator reads a description with no transcript or protein part as a
# genomic one: NC_000017.11:g.7676154G>C, and also 17-7676154-G-C. It answers
# such a description with HTTP 404 when all transcripts are asked, and it
# answers when the MANE Select transcript is asked.
variantvalidator_select <- function(hgvs) {
  if (grepl(":[cnrp]\\.", as.character(hgvs))) "all" else "mane_select"
}

#' Validate and normalize one HGVS variant
#'
#' The HGVS string is percent-encoded before it goes into the URL path, so
#' characters like `?`, `(` and `*` reach VariantValidator intact.
#'
#' @section Genomic descriptions:
#' A transcript description such as `NM_000546.6:c.215C>G` is checked on the
#' transcript it names. For a genomic description such as
#' `NC_000017.11:g.7676154G>C` VariantValidator is asked for the MANE Select
#' transcript, because it answers HTTP 404 when all transcripts are asked for a
#' genomic description. The result then has one row per gene at the position,
#' and `normalized` is the variant on the MANE Select transcript of that gene.
#' A variant in a MANE Plus Clinical transcript that the MANE Select
#' transcript does not cover, such as `NC_000009.12:g.21994300A>T` in CDKN2A,
#' gets a row with the gene, no `protein`, the genomic description in
#' `normalized`, and a warning that the MANE Select limit left no transcript.
#'
#' @param hgvs One HGVS variant, on a transcript or on a chromosome. More than
#'   one value is an error.
#' @param build The genome build of the result: `"GRCh38"` or `"GRCh37"`.
#'   VariantValidator also takes `"hg38"` and `"hg19"`. `chrom`, `pos`, `ref`
#'   and `alt` are on this build, and the `assembly` column names it. A genomic
#'   description is read on the build its accession names.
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
      variantvalidator_select(hgvs),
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
