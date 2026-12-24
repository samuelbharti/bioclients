# MyVariant.info: dbNSFP predictors and ClinVar significance.
#
# Endpoint: https://myvariant.info/v1
#
# Two mistakes here fail with no error, and the tests cover both. Leaving out
# assembly = "hg38" makes MyVariant answer 200 with notfound for every GRCh38
# variant. CADD's rankscore is `raw_rankscore`, so a parser that reads
# `rankscore` as it does for the other predictors gets NA for CADD. The help
# pages of myvariant_variants() and myvariant_parse_record() describe both.
#
# MyVariant's gnomAD data is a snapshot of gnomAD 2.1.1 from 2019, so gnomAD
# frequencies are not read from here. gnomad_frequency() queries gnomAD
# directly.
#
# MyVariant builds the id of a record from the source it loads, so one variant
# can sit under two ids. A ClinVar duplication is filed under
# g.<pos>_<pos+1>dup, where <pos> is the anchor base of the VCF form, and the
# gnomAD data of the same variant is under g.<pos>_<pos+1>ins<bases>. BRCA1
# c.5266dup is chr17:g.43057062_43057063dup in ClinVar's data and
# chr17:g.43057062_43057063insG in gnomAD's. Whether an insertion is a
# duplication depends on the reference sequence, which myvariant_id() does
# not have. So myvariant_variants() asks for both ids, and
# myvariant_parse_batch() joins them.

MYVARIANT_URL <- "https://myvariant.info/v1"

# MyVariant's hard limit on ids per batch POST.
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
#' Needs no network. MyVariant indexes variants by an HGVS `g.` string, so a
#' caller holding chromosome, position, ref and alt needs this to ask about one.
#'
#' @section Variant identity:
#' This formats a variant the way one service wants it written. It is not a
#' canonical variant key and it does not normalize anything. The canonical key
#' is `(assembly, chromosome, position, ref, alt)`, and this package does not
#' build one from arbitrary input.
#'
#' Vectorised: give one value per variant in each argument, or a single value
#' to use for every variant, and get one id per variant back. This is the way
#' to build the `ids` for [myvariant_variants()].
#'
#' A deletion is written the way MyVariant indexes it: `g.<n>del` for one base
#' and `g.<start>_<end>del` for more. MyVariant answers `notfound` for the
#' range form of a 1-base deletion.
#'
#' Any other change of more than one base is written as
#' `g.<start>_<end>delins<alt>`, where the range covers the bases of `ref`.
#' That covers a delins and a change of two or more bases in a row, such as
#' BRAF V600K, `chr7:g.140753336_140753337delinsTT`. It is the id MyVariant
#' files the ClinVar record under. A deletion or an insertion is recognised
#' by its anchor base: `alt` is the first base of `ref`, or `ref` is the first
#' base of `alt`. Without the anchor the change is a delins.
#'
#' @section Duplications:
#' An insertion that repeats the bases next to it is a duplication, such as
#' BRCA1 c.5266dup, `17-43057062-T-TG`. This function has no reference
#' sequence, so it writes every insertion as `g.<pos>_<pos+1>ins<bases>`.
#' MyVariant files the ClinVar record of a duplication under
#' `g.<pos>_<pos+1>dup`. [myvariant_variants()] asks for that id too and
#' reads the ClinVar data from it, so the insertion id is the one to pass.
#'
#' @param chrom A chromosome, with or without a `chr` prefix.
#' @param pos A 1-based VCF position.
#' @param ref,alt Reference and alternate alleles, VCF style, with the anchor
#'   base for an insertion or a deletion. They are used as given: a shared
#'   base at the start of a longer `ref` and `alt` is not trimmed.
#'
#' @return A character vector with one id per variant. A variant with a
#'   missing or empty part gets `NA`, and so does an allele that is not a run
#'   of the letters A, C, G, T and N, such as the VCF alleles `*` and
#'   `<DEL>`.
#'
#' @inherit myvariant_variants references
#'
#' @examples
#' myvariant_id("17", 7676154, "G", "C")
#' myvariant_id("chr1", 100, "AT", "A")
#' myvariant_id("7", 140753336, "AC", "TT")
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

  # The delins form is the default: the bases of `ref` are replaced by `alt`.
  # MyVariant files a ClinVar delins under this id, with both ends of the
  # range written even when `ref` is one base.
  out <- sprintf("chr%s:g.%d_%ddelins%s", chrom, pos, pos + n_ref - 1L, alt)

  is_snv <- which(n_ref == 1L & n_alt == 1L)
  out[is_snv] <- sprintf("chr%s:g.%d%s>%s", chrom, pos, ref, alt)[is_snv]

  # A deletion drops the anchor base, so it starts one base after `pos`. It is
  # a deletion only when `alt` is that anchor base.
  is_del <- which(n_alt == 1L & n_ref > 1L & substr(ref, 1L, 1L) == alt)
  del_start <- pos + 1L
  del_end <- pos + n_ref - 1L
  out[is_del] <- ifelse(
    del_start == del_end,
    sprintf("chr%s:g.%ddel", chrom, del_start),
    sprintf("chr%s:g.%d_%ddel", chrom, del_start, del_end)
  )[is_del]

  # An insertion keeps the anchor base as the first base of `alt`.
  is_ins <- which(n_ref == 1L & n_alt > 1L & substr(alt, 1L, 1L) == ref)
  out[is_ins] <- sprintf(
    "chr%s:g.%d_%dins%s",
    chrom,
    pos,
    pos + 1L,
    substr(alt, 2L, n_alt)
  )[is_ins]

  # A symbolic VCF allele, such as * or <DEL>, has no HGVS form. grepl() is
  # FALSE for NA and for "", so the pattern covers a missing allele too.
  bases <- "^[ACGTN]+$"
  missing <- is.na(chrom) |
    !nzchar(chrom) |
    is.na(pos) |
    !grepl(bases, ref) |
    !grepl(bases, alt)
  out[missing] <- NA_character_
  out
}

# The distinct values of `x`, the most frequent first. Values that appear
# equally often keep the order they are first listed in.
myvariant_by_frequency <- function(x) {
  x <- trimws(as.character(unlist(x, use.names = FALSE)))
  x <- x[!is.na(x) & nzchar(x)]
  values <- unique(x)
  counts <- tabulate(match(x, values), nbins = length(values))
  values[order(-counts, seq_along(values))]
}

# ClinVar keeps one classification per RCV, the record of a variant with one
# condition, and a variant has one RCV per condition. `rcv` arrives as one
# record or as a list of them. The first RCV is not a summary: CFTR F508del
# lists a "risk factor" RCV before 14 that say "Pathogenic". So every distinct
# value is returned, the most frequent first.
#
# One RCV can hold two values, as in "Pathogenic; risk factor", so each value
# is split on ";" and counted by its parts. A variant with one RCV reads as
# that RCV.
#
# The RCVs of a variant also carry its somatic classifications, with nothing
# in the record to mark them: oncogenicity, such as "Oncogenic", and clinical
# impact, such as "Tier I - Strong". They are listed with the germline ones.
# An oncogenicity value of "Benign" or "Uncertain significance" reads the
# same as a germline one, so no rule on the wording can tell the two kinds.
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
  sigs <- as.character(unlist(sigs))
  sigs <- unlist(strsplit(sigs[!is.na(sigs)], ";", fixed = TRUE))
  sigs <- myvariant_by_frequency(sigs)
  if (length(sigs) == 0) NA_character_ else paste(sigs, collapse = "; ")
}

# dbNSFP's genename is one entry per transcript, usually the same symbol
# repeated. Where a readthrough gene overlaps, its name can come first:
# a PMF1 variant lists PMF1-BGLAP on 4 transcripts and then PMF1 on 20. The
# name on the most transcripts is returned, and a tie goes to the first
# listed.
myvariant_gene <- function(record) {
  gene <- myvariant_by_frequency(
    biohttp::pluck_at(record, "dbnsfp", "genename")
  )
  if (length(gene) == 0) NA_character_ else gene[[1]]
}

# The id MyVariant files a ClinVar duplication under, for each insertion id.
# NA for an id that is not an insertion. The dup id holds no bases, so two
# duplications at one anchor share it, and myvariant_add_dup() checks the
# alleles before it uses the record.
myvariant_dup_twin <- function(ids) {
  is_ins <- grepl("^chr[^:]+:g\\.[0-9]+_[0-9]+ins[ACGTN]+$", ids)
  ifelse(is_ins, sub("ins[ACGTN]+$", "dup", ids), NA_character_)
}

# Gives the record of an insertion the ClinVar data MyVariant files under
# the dup id. `by_query` holds the records of a batch answer by id.
#
# The dup record is used only when its ClinVar alleles spell the same
# insertion: one reference base, and an alternate allele of that base and
# the inserted bases. A record that has ClinVar data of its own is left as
# it is.
myvariant_add_dup <- function(record, id, by_query) {
  twin_id <- myvariant_dup_twin(id)
  if (is.na(twin_id) || !is.null(biohttp::pluck_at(record, "clinvar"))) {
    return(record)
  }
  clinvar <- biohttp::pluck_at(by_query[[twin_id]], "clinvar")
  ref <- chr_at(clinvar, "ref")
  alt <- chr_at(clinvar, "alt")
  inserted <- sub("^.*ins", "", id)
  same <- length(ref) == 1L &&
    length(alt) == 1L &&
    !anyNA(c(ref, alt)) &&
    identical(alt, paste0(ref, inserted)) &&
    nchar(ref) == 1L
  if (!same) {
    return(record)
  }
  if (
    is.null(record) ||
      isTRUE(biohttp::pluck_at(record, "notfound", default = FALSE))
  ) {
    record <- list(query = id)
  }
  record$clinvar <- clinvar
  record
}

#' Turn one MyVariant record into a table row
#'
#' Needs no network.
#'
#' @section The CADD field name:
#' Every other dbNSFP predictor exposes `<name>.rankscore`. CADD does not: it is
#' `cadd.raw_rankscore`, and there is no plain `cadd.rankscore`. Following the
#' pattern gives `NA` for CADD on every variant with nothing to indicate it.
#'
#' @section The predictor columns are rank scores:
#' `revel`, `cadd`, `clinpred` and `alphamissense` are dbNSFP rank scores,
#' not the predictors' own scores. A rank score runs from 0 to 1: it is the
#' rank of the variant's score among all the scores dbNSFP holds for that
#' predictor, divided by the number of scores. [vep_variants()] returns the
#' predictors' own scores in `revel`, `cadd_raw` and `cadd_phred`, so its
#' numbers are on another scale. BRAF V600E has a REVEL score of 0.931 and a
#' REVEL rank score of 0.984.
#'
#' @section The ClinVar column:
#' `clinvar_sig` holds every distinct classification among the variant's
#' ClinVar RCV records, joined with `"; "`, the most frequent first. Values
#' that appear equally often keep the order ClinVar lists them in. CFTR
#' F508del reads `"Pathogenic; drug response; risk factor; Likely pathogenic"`.
#' An RCV that holds two values, such as `"Pathogenic; risk factor"`, counts
#' toward each. A variant with one RCV reads as that RCV.
#'
#' The list mixes germline and somatic classifications, because MyVariant
#' does not mark which is which. `"Oncogenic"` is an oncogenicity value and
#' `"Tier I - Strong"` is a clinical impact tier. BRAF V600E reads
#' `"Pathogenic; Tier I - Strong; Tier II - Potential; Likely pathogenic;
#' Oncogenic; not provided; Uncertain significance"`.
#'
#' The column lists what the RCV records say. For ClinVar's own aggregate
#' classification of the variant, with germline, clinical impact and
#' oncogenicity in separate columns, use [clinvar_classification()].
#'
#' @param record A parsed MyVariant record.
#'
#' @return A one-row tibble with these columns:
#'
#'   * `gene`: the gene name dbNSFP lists on the most transcripts.
#'   * `revel`: the REVEL rank score.
#'   * `cadd`: the rank score of the CADD raw score.
#'   * `clinpred`: the ClinPred rank score.
#'   * `alphamissense`: the AlphaMissense rank score.
#'   * `clinvar_sig`: the classifications of the ClinVar RCV records, most
#'     frequent first.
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
    # CADD's key is raw_rankscore, not rankscore. See the section above.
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
#' Needs no network. One row per requested id, in the order asked.
#'
#' @section The notfound flag:
#' MyVariant reports an unknown variant as HTTP 200 with `notfound: true`. That
#' is the source saying it has nothing, which is different from the call
#' failing. Such rows come back as `NA` instead of being dropped, so a caller
#' zipping by position stays aligned.
#'
#' @section Duplications:
#' MyVariant files the ClinVar record of a duplication under
#' `g.<pos>_<pos+1>dup`, and [myvariant_id()] writes the same variant as an
#' insertion. When `body` holds the dup record of an insertion in `ids`, and
#' the record's ClinVar alleles (`clinvar.ref` and `clinvar.alt`) spell that
#' insertion, its ClinVar data is used for the insertion's row.
#' [myvariant_variants()] requests the dup record and those two fields for
#' every insertion.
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
    record <- if (biohttp::is_blank(id)) {
      NULL
    } else {
      myvariant_add_dup(by_query[[id]], id, by_query)
    }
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
#' one a row is: `"ok"` for a row whose chunk was answered, the failing
#' envelope's status for a row whose chunk failed, and `"no_data"` for a blank
#' id, which is never sent. When some chunks failed, the envelope's `detail`
#' gives the number of failed requests. The failing envelope comes back only
#' when every chunk failed.
#'
#' @section Insertions and duplications:
#' For every insertion id, `g.<pos>_<pos+1>ins<bases>`, the request also
#' holds `g.<pos>_<pos+1>dup`, the id MyVariant files a ClinVar duplication
#' under, and the fields `clinvar.ref` and `clinvar.alt`. The ClinVar data
#' of the dup record is used when its alleles spell the same insertion, so
#' BRCA1 c.5266dup, built by [myvariant_id()] as
#' `chr17:g.43057062_43057063insG`, gets its `clinvar_sig`. The row keeps
#' the id that was passed. The two ids travel in one request and count as
#' two toward `chunk_size`. With `fields = "all"` nothing is added to the
#' fields.
#'
#' @section The assembly argument:
#' `assembly` is always sent, `"hg38"` by default. Without it MyVariant
#' answers 200 with `notfound` for every GRCh38 variant, so a whole cohort
#' disappears with no error anywhere. This function has no way to leave it
#' out.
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
#'   `status`. The predictor columns are rank scores, and `clinvar_sig` lists
#'   the classifications of the ClinVar RCV records. See
#'   [myvariant_parse_record()] for both.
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
  # An insertion goes out with its dup id, in the same request, so the status
  # of a row covers both. See myvariant_add_dup().
  twins <- myvariant_dup_twin(usable)
  if (any(!is.na(twins)) && !identical(fields, "all")) {
    fields <- paste(fields, "clinvar.ref,clinvar.alt", sep = ",")
  }
  chunk_of <- myvariant_chunk_of(1L + !is.na(twins), chunk_size)
  chunks <- lapply(split(seq_along(usable), chunk_of), function(rows) {
    send <- c(usable[rows], twins[rows])
    unique(send[!is.na(send)])
  })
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
  # says which one a row is. Each row looks up the chunk its id went out in. A
  # blank id went out in none, so it is "no_data", as in mygene_genes().
  chunk_status <- vapply(
    results,
    function(res) {
      if (isTRUE(res$ok)) "ok" else as.character(res$status %||% "error")
    },
    character(1),
    USE.NAMES = FALSE
  )
  row_chunk <- chunk_of[match(ids, usable)]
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

# The request each id goes out in, given how many ids it stands for. An
# insertion stands for two, itself and its dup id, and the two are never
# split. A request holds at most `size` ids. The one case above that is a
# pair sent with `size` 1.
myvariant_chunk_of <- function(weight, size) {
  chunk <- integer(length(weight))
  at <- 1L
  used <- 0L
  for (i in seq_along(weight)) {
    if (used > 0L && used + weight[[i]] > size) {
      at <- at + 1L
      used <- 0L
    }
    chunk[[i]] <- at
    used <- used + weight[[i]]
  }
  chunk
}
