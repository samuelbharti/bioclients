# ClinGen Allele Registry: canonical allele identity.
#
# One batch POST of newline-delimited HGVS returns a JSON array in input order,
# each element carrying the Canonical Allele id (CAid) plus the cross-references
# that would otherwise need one lookup each: dbSNP, ClinVar allele and variation
# ids, the MyVariant hg38 ids, and the GRCh38 locus.
#
# The batch POST is open and needs no key.
#
# Endpoint: https://reg.clinicalgenome.org/alleles

CLINGEN_REGISTRY_URL <- "https://reg.clinicalgenome.org/alleles"

# The documented rate, used as the default.
CLINGEN_THROTTLE <- list(capacity = 3, fill_time_s = 1)

# The GRCh38 locus as gnomAD writes it, or NULL when ClinGen lists none.
#
# A gnomAD id is chrom-pos-ref-alt in the VCF form: left-aligned, with the base
# before an insertion or a deletion in both `ref` and `alt`. ClinGen's own
# coordinates put an insertion or a deletion at the right end of a repeat, and
# they carry no such base. NM_000492.4:c.1521_1523del comes as start 117559591
# with CTT deleted, and its gnomAD id is 7-117559590-ATCT-A.
#
# gnomAD_4 and gnomAD_3 are on GRCh38. gnomAD_2 is on GRCh37, so it is not
# read.
clingen_gnomad_locus <- function(records) {
  for (group in c("gnomAD_4", "gnomAD_3")) {
    for (entry in records[[group]] %||% list()) {
      id <- as.character(entry$id %||% NA_character_)
      if (!grepl("^[0-9A-Za-z]+-[0-9]+-[ACGTN]+-[ACGTN]+$", id)) {
        next
      }
      parts <- strsplit(id, "-", fixed = TRUE)[[1]]
      return(list(
        chrom = sub("^chr", "", parts[1], ignore.case = TRUE),
        pos = as.integer(parts[2]),
        ref = parts[3],
        alt = parts[4]
      ))
    }
  }
  NULL
}

# Pull the GRCh38 chromosomal locus out of the genomic alleles. This is the
# locus of an allele that has no gnomAD record.
#
# ClinGen's coordinates are interbase (0-based): the G at 7676154 is sent as
# start 7676153, end 7676154. `pos` is turned into the VCF POS. For an SNV or
# any change with bases on both sides, that is start + 1, the first base of
# `ref`. For an insertion or a deletion, where ClinGen sends one side empty,
# VCF puts the variant at the base before it, which is `start` itself. ClinGen
# sends no anchor base, so `ref` and `alt` stay as ClinGen trims them.
clingen_grch38_locus <- function(genomic_alleles) {
  empty <- list(
    chrom = NA_character_,
    pos = NA_integer_,
    ref = NA_character_,
    alt = NA_character_
  )
  for (allele in genomic_alleles) {
    is_grch38 <- identical(allele$referenceGenome, "GRCh38")
    # NC_ is the chromosomal accession. Without it this could be a scaffold.
    is_chromosomal <- any(grepl("^NC_", unlist(allele$hgvs %||% character())))
    if (!is_grch38 || !is_chromosomal || length(allele$coordinates) == 0) {
      next
    }
    coord <- allele$coordinates[[1]]
    start <- suppressWarnings(as.integer(coord$start %||% NA))
    ref <- as.character(coord$referenceAllele %||% NA_character_)
    alt <- as.character(coord$allele %||% NA_character_)
    is_indel <- identical(ref, "") || identical(alt, "")
    return(list(
      chrom = sub(
        "^chr",
        "",
        as.character(allele$chromosome %||% NA_character_),
        ignore.case = TRUE
      ),
      pos = if (is_indel) start else start + 1L,
      ref = ref,
      alt = alt
    ))
  }
  empty
}

# The first id out of an externalRecords group, or NA.
clingen_first_record <- function(records, group, field) {
  entries <- records[[group]]
  if (is.null(entries) || length(entries) == 0) {
    return(NA)
  }
  entries[[1]][[field]] %||% NA
}

# Every GRCh38 MyVariant id ClinGen lists for the allele, in ClinGen's order.
clingen_myvariant_ids <- function(records) {
  ids <- vapply(
    records[["MyVariantInfo_hg38"]] %||% list(),
    function(entry) as.character(entry$id %||% NA_character_),
    character(1)
  )
  ids[!is.na(ids) & nzchar(ids)]
}

# The MyVariant id of a gnomAD locus, or NA when there is no locus.
#
# MyVariant keeps its gnomAD and ClinVar data under the id of the left-aligned
# VCF record, which is the id myvariant_id() writes. ClinGen does not always
# list that id. For NM_000314.8:c.800del it lists only chr10:g.87958018del,
# the right end of a repeat, and MyVariant keeps the ClinVar data under
# chr10:g.87958013del, the id of 10-87958012-TA-T.
clingen_build_myvariant <- function(locus) {
  if (is.null(locus)) {
    return(NA_character_)
  }
  myvariant_id(locus$chrom, locus$pos, locus$ref, locus$alt)
}

# The listed MyVariant id to report for an allele with no gnomAD locus.
#
# For an insertion or a deletion in a repeat ClinGen can list two ids. The
# first sits at the right end of the repeat, where HGVS puts the change, and
# the other at the left end, where VCF puts it. The left one is the id with
# the lowest start position. NM_000492.4:c.1521_1523del is listed as
# chr7:g.117559592_117559594del and chr7:g.117559591_117559593del, and only
# the second carries ClinVar data in MyVariant.
clingen_pick_myvariant <- function(ids) {
  if (length(ids) == 0) {
    return(NA_character_)
  }
  start <- suppressWarnings(as.integer(
    sub("^[^:]*:g\\.([0-9]+).*$", "\\1", ids)
  ))
  if (length(ids) == 1 || anyNA(start)) {
    return(ids[1])
  }
  ids[which.min(start)]
}

#' Turn one Allele Registry element into a table row
#'
#' Needs no network.
#'
#' @section Unresolved inputs:
#' ClinGen answers an input it could not resolve with an object carrying no
#' `@id`, and an `errorType`/`message` instead. That becomes a row with
#' `resolved = FALSE` and the reason. Dropping it would shift every later row
#' onto the wrong variant and lose the reason the input was rejected.
#'
#' @section A valid allele can be unregistered:
#' ClinGen answers a valid HGVS string for an allele nobody has registered
#' with the blank-node id `"_:CA"` and the loci filled in. That row has
#' `resolved = TRUE` and the GRCh38 locus, but `caid` is `NA` and `reason`
#' says the allele is not registered.
#'
#' @section The GRCh38 locus:
#' `chrom`, `pos`, `ref` and `alt` are the VCF values of the allele on GRCh38.
#' They are read from the gnomAD record ClinGen lists for the allele, gnomAD 4
#' first and then gnomAD 3. A gnomAD id is left-aligned, and it has the base
#' before an insertion or a deletion in both `ref` and `alt`, so
#' `NM_000492.4:c.1521_1523del` is `7`, `117559590`, `ATCT`, `A`.
#'
#' An allele with no gnomAD record gets ClinGen's own coordinates. ClinGen
#' sends them interbase (0-based), and `pos` is turned into the 1-based VCF
#' POS: the first base of `ref` for an SNV or any change with bases on both
#' sides, and the base before the event for an insertion or a deletion.
#' ClinGen sends no base before the event, so one of `ref` and `alt` is `""`
#' on such a row. ClinGen also puts an insertion or a deletion at the right
#' end of a repeat, so on a row with an empty `ref` or `alt`, `pos` can be to
#' the right of the VCF position.
#'
#' @section The MyVariant id:
#' `myvariant_hg38` is the id to pass to [myvariant_variants()]. When ClinGen
#' lists a gnomAD record for the allele, the id is built from that locus with
#' [myvariant_id()]. MyVariant keeps its gnomAD and ClinVar data under the id
#' of the left-aligned locus, and ClinGen does not always list that id. For
#' `NM_000314.8:c.800del` ClinGen lists only `chr10:g.87958018del`, at the
#' right end of a repeat, and MyVariant keeps the ClinVar data under
#' `chr10:g.87958013del`. An insertion is written `g.<pos>_<pos+1>ins<bases>`,
#' and [myvariant_variants()] finds the ClinVar data of a duplication from
#' that id.
#'
#' An allele with no gnomAD record gets an id ClinGen lists: the single one,
#' or of several the one with the lowest start position, which is the one at
#' the left end of a repeat.
#'
#' `myvariant_hg38_all` holds every id ClinGen lists, in ClinGen's order,
#' joined with `;`. The built id comes after them when ClinGen does not list
#' it.
#'
#' @param element One parsed Allele Registry element.
#'
#' @return A one-row tibble of `resolved`, `caid`, `reason`, `rsid`,
#'   `clinvar_allele_id`, `clinvar_variation_id`, `myvariant_hg38`,
#'   `myvariant_hg38_all`, `chrom`, `pos`, `ref`, `alt`, and `title`.
#'
#' @inherit clingen_alleles references
#'
#' @examples
#' clingen_parse_allele(list(errorType = "IncorrectHgvsPosition"))
#'
#' @export
clingen_parse_allele <- function(element) {
  caid_url <- element[["@id"]] %||% NA_character_
  if (is.na(caid_url)) {
    return(tibble::tibble(
      resolved = FALSE,
      caid = NA_character_,
      reason = as.character(
        element$message %||% element$errorType %||% "not resolved"
      ),
      rsid = NA_character_,
      clinvar_allele_id = NA_integer_,
      clinvar_variation_id = NA_integer_,
      myvariant_hg38 = NA_character_,
      myvariant_hg38_all = NA_character_,
      chrom = NA_character_,
      pos = NA_integer_,
      ref = NA_character_,
      alt = NA_character_,
      title = NA_character_
    ))
  }
  records <- element$externalRecords %||% list()
  rs <- clingen_first_record(records, "dbSNP", "rs")
  gnomad <- clingen_gnomad_locus(records)
  locus <- gnomad %||% clingen_grch38_locus(element$genomicAlleles %||% list())
  listed <- clingen_myvariant_ids(records)
  built <- clingen_build_myvariant(gnomad)
  myvariant <- c(listed, setdiff(built, c(listed, NA_character_)))
  # An allele nobody has registered comes back with the blank-node id "_:CA"
  # and its loci filled in. It has no CA id to report.
  caid <- basename(as.character(caid_url))
  registered <- grepl("^CA[0-9]+$", caid)
  tibble::tibble(
    resolved = TRUE,
    caid = if (registered) caid else NA_character_,
    reason = if (registered) {
      NA_character_
    } else {
      "not registered in the Allele Registry, so it has no CA id"
    },
    rsid = if (is.na(rs)) NA_character_ else paste0("rs", rs),
    clinvar_allele_id = as.integer(
      clingen_first_record(records, "ClinVarAlleles", "alleleId")
    ),
    clinvar_variation_id = as.integer(
      clingen_first_record(records, "ClinVarVariations", "variationId")
    ),
    myvariant_hg38 = if (is.na(built)) {
      clingen_pick_myvariant(listed)
    } else {
      built
    },
    myvariant_hg38_all = if (length(myvariant) == 0) {
      NA_character_
    } else {
      paste(myvariant, collapse = ";")
    },
    chrom = locus$chrom,
    pos = locus$pos,
    ref = locus$ref,
    alt = locus$alt,
    title = as.character(
      (element$communityStandardTitle %||% list(NA_character_))[[1]]
    )
  )
}

#' Turn an Allele Registry batch response into a table
#'
#' Needs no network. One row per element, in the order returned, which is the
#' order asked.
#'
#' @param body A parsed Allele Registry response, an array.
#'
#' @return A tibble with one row per element.
#'
#' @inherit clingen_alleles references
#'
#' @export
clingen_parse_batch <- function(body) {
  if (is.null(body) || length(body) == 0) {
    return(NULL)
  }
  tibble::as_tibble(do.call(rbind, lapply(body, clingen_parse_allele)))
}

#' Resolve HGVS to canonical allele ids
#'
#' One batched POST. The response comes back in input order.
#'
#' Only the usable inputs are sent. An `NA` or a blank input still gets its
#' row, with `resolved = FALSE`, so row `i` always answers `hgvs[i]`. If
#' ClinGen sends back a different number of records than it was sent, the rows
#' cannot be matched to the inputs, so the result is an `error` envelope.
#'
#' @param hgvs HGVS strings.
#' @param throttle A throttle spec. Defaults to the documented 3 per second.
#' @param ... Passed to [biohttp::perform()] indirectly through the request.
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per entry
#'   in `hgvs`, in the same order: an `hgvs` column holding the input, then the
#'   columns described in [clingen_parse_allele()].
#'
#' @references
#' Pawliczek et al. (2018). ClinGen Allele Registry links information about
#' genetic variants. Human Mutation 39(11), 1690-1701.
#' \doi{10.1002/humu.23637}
#'
#' Service documentation: <https://reg.clinicalgenome.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(clingen_alleles("NM_000546.6:c.215C>G"))
#' }
#'
#' @export
clingen_alleles <- function(hgvs, throttle = CLINGEN_THROTTLE, ...) {
  hgvs <- as.character(hgvs %||% character())
  # A blank is not sent, but it keeps its place, so later rows stay aligned.
  usable <- !is.na(hgvs) & nzchar(trimws(hgvs))
  if (!any(usable)) {
    return(biohttp::status_no_data(
      source = "ClinGen",
      detail = "no HGVS strings were supplied"
    ))
  }
  # file=hgvs means the body is newline-delimited text, not JSON.
  #
  # biohttp has get_json(), post_json() and get_text(), and none of them sends a
  # text/plain body. So the request is built with httr2 and then handed to
  # biohttp::req_defaults() and biohttp::perform(), and every transport rule
  # still applies: retries, the circuit breaker, the envelope, redacted headers.
  # A direct call to httr2::req_perform() would skip all of them.
  req <- httr2::request(CLINGEN_REGISTRY_URL)
  req <- httr2::req_url_query(req, file = "hgvs")
  req <- httr2::req_body_raw(
    req,
    paste(hgvs[usable], collapse = "\n"),
    "text/plain"
  )
  req <- biohttp::req_defaults(req, timeout = 30, throttle = throttle, ...)
  res <- biohttp::perform(req, "ClinGen")
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- clingen_parse_batch(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "ClinGen",
      http = res$http,
      detail = "the Allele Registry returned no records"
    ))
  }
  # ClinGen answers in input order and carries no copy of the input, so the
  # only link between a record and its input is its position.
  if (nrow(parsed) != sum(usable)) {
    return(biohttp::status_error(
      source = "ClinGen",
      http = res$http,
      error = "ClinGen returned a different number of records than were sent.",
      detail = paste0(
        "sent ",
        sum(usable),
        " HGVS strings and got ",
        nrow(parsed),
        " records back, so no record can be matched to its input"
      )
    ))
  }
  blank <- clingen_parse_allele(list(message = "no HGVS string was supplied"))
  out <- blank[rep(1L, length(hgvs)), ]
  out[usable, ] <- parsed
  out <- tibble::add_column(out, hgvs = hgvs, .before = 1)
  biohttp::status_ok(data = out, source = "ClinGen", http = res$http)
}
