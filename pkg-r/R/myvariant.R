# MyVariant.info: dbNSFP predictors and ClinVar significance.
#
# Ported from a sibling app's api_myvariant.R, which is the better of the two
# copies. variant-reviewer/R/api_myvariant.R is the other.
#
# THIS FILE HAS TWO TRAPS THAT FAIL SILENTLY. Both are in the tests.
#
# 1. assembly = "hg38" is load-bearing. Omit it and MyVariant answers HTTP 200
#    with {notfound: true} for every GRCh38 variant. Nothing errors, nothing
#    warns, the variants simply vanish.
#
# 2. dbNSFP exposes CADD's rankscore as `raw_rankscore`. There is no plain
#    `cadd.rankscore` key, so a reader that follows the pattern of every other
#    predictor gets NA for CADD on every variant, forever, with no error.
#
# AND ONE THING NOT TO DO.
#
# Do not read gnomAD frequencies from here. MyVariant's snapshot is gnomAD 2.1.1
# from 2019. Query gnomAD directly with gnomad_frequency().
#
# Endpoint: https://myvariant.info/v1

MYVARIANT_URL <- "https://myvariant.info/v1"

# The verified batch limit, recorded in a sibling app's source registry as a
# hard limit instead of tuning.
MYVARIANT_BATCH <- 1000L

MYVARIANT_FIELDS <- paste(
  "dbnsfp.genename",
  "dbnsfp.revel",
  "dbnsfp.cadd",
  "dbnsfp.clinpred",
  "dbnsfp.alphamissense",
  "clinvar.rcv.clinical_significance",
  sep = ","
)

#' Build a MyVariant identifier from variant components
#'
#' Pure. MyVariant indexes variants by an HGVS `g.` string, so a caller holding
#' chromosome, position, ref and alt needs this to ask about one.
#'
#' @section This is not variant identity:
#' This formats a variant the way one service wants it written. It is not a
#' canonical variant key and it does not normalize anything. The canonical key
#' is `(assembly, chromosome, position, ref, alt)`, and turning arbitrary input
#' into one is `vcfcanon`'s job, not this package's.
#'
#' Vectorised: give one value per variant in each argument, or a single value
#' to use for every variant, and get one id per variant back. This is the way
#' to build the `ids` for [myvariant_variants()].
#'
#' A deletion is written the way MyVariant indexes it: `g.<n>del` for one base
#' and `g.<start>_<end>del` for more. MyVariant answers `notfound` for the
#' range form of a 1-base deletion.
#'
#' @param chrom A chromosome, with or without a `chr` prefix.
#' @param pos A 1-based VCF position.
#' @param ref,alt Reference and alternate alleles, VCF style, with the anchor
#'   base for an insertion or a deletion.
#'
#' @return A character vector with one id per variant. A variant with a
#'   missing or empty part gets `NA`.
#'
#' @inherit myvariant_variants references
#'
#' @examples
#' myvariant_id("17", 7676154, "G", "C")
#' myvariant_id("chr1", 100, "AT", "A")
#' myvariant_id(c("17", "13"), c(7676154, 32340300), c("G", "GT"), c("C", "G"))
#'
#' @export
myvariant_id <- function(chrom, pos, ref, alt) {
  parts <- list(chrom = chrom, pos = pos, ref = ref, alt = alt)
  n <- max(lengths(parts))
  if (any(!lengths(parts) %in% c(1L, n))) {
    stop(
      "chrom, pos, ref and alt need the same length, or length 1",
      call. = FALSE
    )
  }
  chrom <- rep_len(sub("^chr", "", as.character(chrom), ignore.case = TRUE), n)
  pos <- rep_len(as.integer(pos), n)
  ref <- rep_len(toupper(as.character(ref)), n)
  alt <- rep_len(toupper(as.character(alt)), n)
  n_ref <- nchar(ref)
  n_alt <- nchar(alt)

  # The substitution form is the default. A delins also gets it: if MyVariant
  # does not index it, the answer is no_data, which is honest.
  out <- sprintf("chr%s:g.%d%s>%s", chrom, pos, ref, alt)

  # A deletion drops the anchor base, so it starts one base after `pos`.
  is_del <- which(n_alt == 1L & n_ref > 1L)
  del_start <- pos + 1L
  del_end <- pos + n_ref - 1L
  out[is_del] <- ifelse(
    del_start == del_end,
    sprintf("chr%s:g.%ddel", chrom, del_start),
    sprintf("chr%s:g.%d_%ddel", chrom, del_start, del_end)
  )[is_del]

  is_ins <- which(n_ref == 1L & n_alt > 1L)
  out[is_ins] <- sprintf(
    "chr%s:g.%d_%dins%s",
    chrom,
    pos,
    pos + 1L,
    substr(alt, 2L, n_alt)
  )[is_ins]

  missing <- is.na(chrom) |
    !nzchar(chrom) |
    is.na(pos) |
    is.na(ref) |
    is.na(alt) |
    !nzchar(ref) |
    !nzchar(alt)
  out[missing] <- NA_character_
  out
}

# ClinVar significance arrives as a string, or as a list of them across
# submissions. Collapse to one representative.
myvariant_clinvar_sig <- function(record) {
  rcv <- biohttp::pluck_at(record, "clinvar", "rcv")
  if (is.null(rcv)) {
    return(NA_character_)
  }
  sigs <- if (!is.null(rcv$clinical_significance)) {
    rcv$clinical_significance
  } else {
    unlist(lapply(rcv, function(entry) entry$clinical_significance))
  }
  sigs <- unlist(sigs)
  if (length(sigs) == 0) NA_character_ else as.character(sigs)[[1]]
}

# dbNSFP's genename is one entry per transcript, usually the same symbol
# repeated. Reduce to one representative.
myvariant_gene <- function(record) {
  gene <- biohttp::pluck_at(record, "dbnsfp", "genename")
  if (is.null(gene) || length(gene) == 0) {
    return(NA_character_)
  }
  as.character(unlist(gene, use.names = FALSE))[[1]]
}

#' Turn one MyVariant record into a table row
#'
#' Pure.
#'
#' @section CADD's key is not what you would guess:
#' Every other dbNSFP predictor exposes `<name>.rankscore`. CADD does not: it is
#' `cadd.raw_rankscore`, and there is no plain `cadd.rankscore`. Following the
#' pattern gives `NA` for CADD on every variant with nothing to indicate it.
#'
#' @param record A parsed MyVariant record.
#'
#' @return A one-row tibble of `gene`, `revel`, `cadd`, `clinpred`,
#'   `alphamissense`, and `clinvar_sig`.
#'
#' @inherit myvariant_variants references
#'
#' @examples
#' record <- list(dbnsfp = list(
#'   genename = list("TP53"),
#'   cadd = list(raw_rankscore = 0.17018),
#'   revel = list(rankscore = 0.4)
#' ))
#' myvariant_parse_record(record)
#'
#' @export
myvariant_parse_record <- function(record) {
  tibble::tibble(
    gene = myvariant_gene(record),
    revel = num_at(biohttp::pluck_at(record, "dbnsfp", "revel"), "rankscore"),
    # raw_rankscore, NOT rankscore. See the section above.
    cadd = num_at(
      biohttp::pluck_at(record, "dbnsfp", "cadd"),
      "raw_rankscore"
    ),
    clinpred = num_at(
      biohttp::pluck_at(record, "dbnsfp", "clinpred"),
      "rankscore"
    ),
    alphamissense = num_at(
      biohttp::pluck_at(record, "dbnsfp", "alphamissense"),
      "rankscore"
    ),
    clinvar_sig = myvariant_clinvar_sig(record)
  )
}

#' Turn a MyVariant batch response into a table
#'
#' Pure. One row per requested id, in the order asked.
#'
#' @section notfound is an answer, not an error:
#' MyVariant reports an unknown variant as HTTP 200 with `notfound: true`. That
#' is the source saying it has nothing, which is different from the call
#' failing. Such rows come back as `NA` instead of being dropped, so a caller
#' zipping by position stays aligned.
#'
#' @param body A parsed MyVariant batch response, a flat array.
#' @param ids The MyVariant ids that were requested, in order. An `NA` or
#'   blank id gets a row of `NA`.
#'
#' @return A tibble with one row per entry in `ids`, plus an `id` column.
#'
#' @inherit myvariant_variants references
#'
#' @examples
#' body <- list(list(query = "chr17:g.7676154G>C", dbnsfp = list(
#'   genename = list("TP53"), cadd = list(raw_rankscore = 0.17)
#' )))
#' myvariant_parse_batch(body, "chr17:g.7676154G>C")
#'
#' @export
myvariant_parse_batch <- function(body, ids) {
  by_query <- list()
  for (record in body) {
    query <- biohttp::pluck_at(record, "query")
    if (!biohttp::is_blank(query)) {
      by_query[[query]] <- record
    }
  }
  rows <- lapply(ids, function(id) {
    # An NA or blank id was never sent, so it gets the NA row too.
    record <- if (biohttp::is_blank(id)) NULL else by_query[[id]]
    row <- if (
      is.null(record) ||
        isTRUE(biohttp::pluck_at(record, "notfound", default = FALSE))
    ) {
      myvariant_empty_row()
    } else {
      myvariant_parse_record(record)
    }
    cbind(tibble::tibble(id = as.character(id)), row)
  })
  tibble::as_tibble(do.call(rbind, rows))
}

myvariant_empty_row <- function() {
  tibble::tibble(
    gene = NA_character_,
    revel = NA_real_,
    cadd = NA_real_,
    clinpred = NA_real_,
    alphamissense = NA_real_,
    clinvar_sig = NA_character_
  )
}

#' Annotate many variants in batch requests
#'
#' MyVariant takes at most 1000 ids per POST, see `MYVARIANT_BATCH`. A longer
#' list is split into chunks, the chunks are sent through
#' [biohttp::post_json_many()], and the records are matched back onto `ids` in
#' input order. Only usable ids are sent. An `NA` or blank id, a variant
#' MyVariant does not know, and an id from a chunk that failed all get a row of
#' `NA`, so row `i` always answers `ids[i]`. The `status` column says which
#' is which: `"ok"` for a row whose chunk was answered, the failing envelope's
#' status for a row whose chunk failed, and `"no_data"` for a blank id, which
#' is never sent. When some chunks failed, the envelope's `detail` says how
#' many. Only when every chunk failed is the failing envelope returned.
#'
#' @section assembly is not optional:
#' `assembly = "hg38"` is always sent. Without it MyVariant answers 200 with
#' `notfound` for every GRCh38 variant, so a whole cohort disappears with no
#' error anywhere. There is no way to omit it through this function, and that is
#' deliberate.
#'
#' @param ids MyVariant ids. Build them with [myvariant_id()].
#' @param assembly The genome assembly. Changing this from `"hg38"` only makes
#'   sense for GRCh37 coordinates.
#' @param fields The MyVariant fields to request.
#' @param chunk_size Ids per request, from 1 to `MYVARIANT_BATCH`.
#' @param ... Passed to [biohttp::post_json_many()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per entry in
#'   `ids`, in the same order: the columns of [myvariant_parse_batch()] plus
#'   `status`.
#'
#' @references
#' Xin et al. (2016). High-performance web services for querying gene and
#' variant annotation. Genome Biology 17, 91.
#' \doi{10.1186/s13059-016-0953-9}
#'
#' Service documentation: <https://myvariant.info/>
#'
#' @examples
#' \donttest{
#' ids <- myvariant_id("17", 7676154, "G", "C")
#' biohttp::body_or_null(myvariant_variants(ids))
#' }
#'
#' @export
myvariant_variants <- function(
  ids,
  assembly = "hg38",
  fields = MYVARIANT_FIELDS,
  chunk_size = MYVARIANT_BATCH,
  ...
) {
  ids <- as.character(ids %||% character())
  # A blank is not sent, but it keeps its row, so later rows stay aligned.
  usable <- unique(ids[!is.na(ids) & nzchar(trimws(ids))])
  if (length(usable) == 0) {
    return(biohttp::status_no_data(
      source = "MyVariant",
      detail = "no variant ids were supplied"
    ))
  }
  if (
    length(chunk_size) != 1 ||
      is.na(chunk_size) ||
      chunk_size < 1 ||
      chunk_size > MYVARIANT_BATCH
  ) {
    stop(
      "chunk_size has to be between 1 and ",
      MYVARIANT_BATCH,
      ", the MyVariant limit per request",
      call. = FALSE
    )
  }
  chunks <- split(usable, ceiling(seq_along(usable) / chunk_size))
  results <- biohttp::post_json_many(
    paste0(
      MYVARIANT_URL,
      "/variant?assembly=",
      assembly,
      "&fields=",
      utils::URLencode(fields, reserved = TRUE)
    ),
    bodies = lapply(chunks, function(chunk) {
      list(ids = paste(chunk, collapse = ","))
    }),
    source = "MyVariant",
    ...
  )
  answered <- Filter(function(res) isTRUE(res$ok), results)
  if (length(answered) == 0) {
    return(results[[1]])
  }
  # Every answered chunk is a flat array of records echoing their id as
  # `query`, so the arrays join into one and the parser matches them back onto
  # the caller's ids. An id from a failed chunk has no record and gets NA.
  records <- unlist(
    lapply(answered, function(res) res$data),
    recursive = FALSE,
    use.names = FALSE
  )
  failed <- length(results) - length(answered)
  out <- myvariant_parse_batch(records, ids)
  # A failed chunk and an unknown variant both give a row of NA, so `status`
  # says which. Each row looks up the chunk its id went out in. A blank id
  # went out in none, so it is "no_data", as in mygene_genes().
  chunk_status <- vapply(
    results,
    function(res) {
      if (isTRUE(res$ok)) "ok" else as.character(res$status %||% "error")
    },
    character(1),
    USE.NAMES = FALSE
  )
  row_chunk <- ceiling(match(ids, usable) / chunk_size)
  out$status <- ifelse(is.na(row_chunk), "no_data", chunk_status[row_chunk])
  biohttp::envelope(
    "ok",
    data = out,
    source = "MyVariant",
    http = answered[[1]]$http,
    detail = if (failed > 0) {
      paste0(
        failed,
        " of ",
        length(results),
        " requests failed, so their ids are NA rows"
      )
    }
  )
}
