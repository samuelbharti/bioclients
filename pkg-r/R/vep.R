# Ensembl VEP: consequence prediction.
#
# Endpoint: https://rest.ensembl.org/vep/homo_sapiens/region for GRCh38, and
# the same route on https://grch37.rest.ensembl.org for GRCh37.
#
# VEP takes at most 200 variants per POST, and a 201st returns an error body.
#
# The `variants` body has to serialise as a JSON array. A named R list becomes
# a JSON object and VEP answers 500, so the unname() calls are load-bearing.
#
# dbNSFP=<cols> is never requested. It returns comma-joined multi-transcript
# strings in dbNSFP's own order, which does not line up with the transcript
# VEP reports, so its values would belong to a different transcript than the
# rest of the row.
#
# The help pages of vep_parse_element() and vep_parse_batch() describe three
# more quirks: AlphaMissense is nested per transcript, VEP left-trims and
# renumbers indels, and VEP does not promise response order. Because of the
# last two, results are matched back by variant identity.

VEP_URL <- "https://rest.ensembl.org/vep/homo_sapiens/region"

# Ensembl serves GRCh37 from a host of its own, on the same route.
VEP_URL_GRCH37 <- "https://grch37.rest.ensembl.org/vep/homo_sapiens/region"

# The names `assembly` takes, matched without regard to case. hg38 and hg19
# are the UCSC names of the two assemblies.
VEP_ASSEMBLIES <- c(
  grch38 = "GRCh38",
  hg38 = "GRCh38",
  grch37 = "GRCh37",
  hg19 = "GRCh37"
)

# The `assembly` argument as "GRCh38" or "GRCh37". The argument's default is
# the vector of both names, which means the first. Any other name is an
# argument error, raised before any request.
vep_assembly <- function(assembly) {
  if (is.null(assembly) || identical(assembly, c("GRCh38", "GRCh37"))) {
    return("GRCh38")
  }
  known <- if (is.character(assembly) && length(assembly) == 1) {
    VEP_ASSEMBLIES[tolower(assembly)]
  } else {
    NA_character_
  }
  if (is.na(known)) {
    stop(
      '`assembly` has to be "GRCh38" (or "hg38") or "GRCh37" (or "hg19")',
      call. = FALSE
    )
  }
  unname(known)
}

# The endpoint that reads positions on the given assembly.
vep_url <- function(assembly) {
  if (identical(assembly, "GRCh37")) VEP_URL_GRCH37 else VEP_URL
}

# The flags sent for an assembly. GRCh37 has no MANE, so its row is chosen
# with the canonical flag, see vep_pick_transcript(). The flag is added
# unless the caller set it either way.
vep_assembly_options <- function(options, assembly) {
  if (identical(assembly, "GRCh37") && !("canonical" %in% names(options))) {
    options <- c(options, list(canonical = 1))
  }
  options
}

# What a caller is told about a GRCh37 variant on `chrM` or `M`.
VEP_HG19_CHRM_NOTE <- paste(
  "On GRCh37, Ensembl's MT is the rCRS sequence (NC_012920), and the chrM of",
  "UCSC hg19 is an older mitochondrial sequence (NC_001807) with other",
  "coordinates. A variant on chrM or M is not sent. Write the chromosome as",
  "MT when the position is an rCRS position."
)

# TRUE for each input that is not sent: on GRCh37, a variant whose chromosome
# is written `chrM` or `M`. Sending it as MT could annotate another base with
# no sign. GRCh38 has one mitochondrial sequence under both names.
vep_hg19_chrm <- function(chrom, assembly) {
  identical(assembly, "GRCh37") &
    grepl("^(chr)?M$", as.character(chrom), ignore.case = TRUE)
}

# VEP's hard limit on variants per POST request.
VEP_BATCH <- 200L

# Genome order for the chunking in vep_variants_all(): 1-22, X, Y, MT, then
# anything else by name. A stable order makes chunk boundaries reproducible
# across variant sets that share a background, such as two runs over
# overlapping coding regions. biohttp caches each chunk under its exact
# request body, so stable boundaries let that cache hit between two calls.
# Position and allele only break ties.
vep_sort_order <- function(chrom, pos, ref, alt) {
  known <- c(as.character(1:22), "X", "Y", "MT")
  bare <- toupper(vep_chrom(chrom))
  rank <- match(bare, known)
  rank[is.na(rank)] <- length(known) + 1L
  order(rank, bare, as.integer(pos), toupper(ref), toupper(alt))
}

#' The default rate limit for VEP requests
#'
#' Ensembl publishes no formal limit for the REST service, but an unpaced
#' burst of 100 or so requests trips a 429 partway through. One request per
#' second avoids that and still finishes a typical chunk count in a few
#' minutes. [vep_variants_all()] applies it by default.
#'
#' @return A throttle spec, see `biohttp::req_defaults()`'s `throttle`
#'   argument.
#'
#' @inherit vep_variants references
#'
#' @examples
#' vep_default_throttle()
#'
#' @export
vep_default_throttle <- function() {
  list(capacity = 1, fill_time_s = 1)
}

#' The request flags VEP is asked for by default
#'
#' Needs no network. The default for the `options` argument of [vep_variants()]
#' and [vep_variants_all()]. Start from this and add to it instead of replacing
#' it, because `vcf_string` is one of the identities results are matched on and
#' `mane` is what [vep_pick_transcript()] chooses by.
#'
#' @section Supported flags:
#' Every entry is a VEP request parameter, sent as `name=value` on the query
#' string. `TRUE` and `1` send `name=1`; `FALSE`, `0` and `NULL` omit the flag.
#' Names are case sensitive and spelled the way VEP spells them. The flags
#' this package parses are:
#'
#' * `AlphaMissense`, `mane`, `numbers`, `vcf_string`: the defaults.
#' * `af`, `af_gnomade`, `af_gnomadg`: colocated variant frequencies, read by
#'   [vep_parse_colocated()].
#' * `CADD`, `SpliceAI`, `REVEL`: per-transcript predictor scores, read by
#'   [vep_parse_element()].
#' * `hgvs`: `hgvsc` and `hgvsp` notation per transcript.
#' * `canonical`: marks the canonical transcript.
#' * `pick`, `pick_allele_gene`: ask VEP to return one transcript per variant
#'   or per allele and gene, instead of all of them.
#' * `protein`, `domains`, `variant_class`: extra transcript annotation, carried
#'   through untouched in the response for a caller parsing it directly.
#' * `LoF`: LOFTEE, read into the `lof` column.
#'
#' `dbNSFP` is refused. It returns comma-joined multi-transcript strings in
#' dbNSFP's own order, not aligned to the transcript being reported, so the
#' values would belong to a different transcript than the rest of the row.
#'
#' @return A named list of flags.
#'
#' @inherit vep_variants references
#'
#' @examples
#' vep_default_options()
#' c(vep_default_options(), list(CADD = 1, REVEL = 1))
#'
#' @export
vep_default_options <- function() {
  list(AlphaMissense = 1, mane = 1, numbers = 1, vcf_string = 1)
}

# Turn the options list into the query string VEP takes. It has no side
# effects.
vep_query_string <- function(options) {
  if (is.null(options) || length(options) == 0) {
    return("")
  }
  labels <- names(options)
  if (is.null(labels) || any(is.na(labels) | !nzchar(labels))) {
    stop("VEP options have to be a named list of flags", call. = FALSE)
  }
  if ("dbNSFP" %in% labels) {
    stop(
      "dbNSFP is not supported: it returns values in dbNSFP's own transcript ",
      "order, not aligned to the transcript VEP reports. See the note at the ",
      "top of R/vep.R.",
      call. = FALSE
    )
  }
  parts <- character()
  for (label in labels) {
    value <- options[[label]]
    off <- is.null(value) ||
      isFALSE(value) ||
      identical(as.character(value), "0")
    if (off) {
      next
    }
    if (isTRUE(value)) {
      value <- 1
    }
    parts <- c(
      parts,
      paste0(label, "=", utils::URLencode(as.character(value), reserved = TRUE))
    )
  }
  paste(parts, collapse = "&")
}

# The four variant components have to line up one to one. R would recycle a
# shorter vector into variants nobody asked for, or order() would fail
# halfway through, so unequal lengths are refused before anything is sent.
vep_check_lengths <- function(chrom, pos, ref, alt) {
  sizes <- c(length(chrom), length(pos), length(ref), length(alt))
  if (length(unique(sizes)) > 1) {
    stop(
      "chrom, pos, ref and alt have to be the same length, not ",
      paste(sizes[1:3], collapse = ", "),
      " and ",
      sizes[[4]],
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# The chromosome name VEP knows: no `chr` prefix, and MT for the
# mitochondrion. VEP answers intergenic_variant for a variant sent on `M`,
# with no error.
vep_chrom <- function(chrom) {
  bare <- sub("^chr", "", as.character(chrom), ignore.case = TRUE)
  bare[toupper(bare) %in% c("M", "MT")] <- "MT"
  bare
}

#' Build a VEP region string from variant components
#'
#' Needs no network. VEP's region endpoint takes a VCF-like string.
#'
#' @param chrom A chromosome, with or without a `chr` prefix. The
#'   mitochondrion can be written `M`, `chrM` or `MT`. It is sent as `MT`,
#'   the name Ensembl uses. That holds for GRCh38. On GRCh37, [vep_variants()]
#'   does not send a variant written `M` or `chrM`, see its GRCh37 section.
#' @param pos A 1-based position.
#' @param ref,alt Reference and alternate alleles.
#'
#' @return A single string.
#'
#' @inherit vep_variants references
#'
#' @examples
#' vep_region("7", 140753336, "A", "T")
#' vep_region("chrM", 3243, "A", "G")
#'
#' @export
vep_region <- function(chrom, pos, ref, alt) {
  chrom <- vep_chrom(chrom)
  paste(chrom, as.integer(pos), ".", toupper(ref), toupper(alt), ".", ".", ".")
}

#' Build the variant key VEP results are matched on
#'
#' Needs no network. `vep_variants()` returns a `key` column built this way, so
#' this is what a caller uses to join the result back onto its own variant
#' table. Only the `chr` prefix is taken off the chromosome, so `chrM` gives a
#' key that starts with `M`.
#'
#' @inheritParams vep_region
#'
#' @return A single string, `chrom-pos-ref-alt`.
#'
#' @inherit vep_variants references
#'
#' @examples
#' vep_key("7", 140753336, "A", "T")
#' vep_key("chr7", 140753336, "a", "t")
#'
#' @export
vep_key <- function(chrom, pos, ref, alt) {
  paste(
    sub("^chr", "", as.character(chrom), ignore.case = TRUE),
    as.integer(pos),
    toupper(ref),
    toupper(alt),
    sep = "-"
  )
}

# The form of a key that results are matched on. vep_region() sends the
# mitochondrion as MT whatever the caller wrote, and VEP echoes MT, so a key
# that starts with M is read as MT here. The `key` column still shows the
# caller's own form.
vep_match_key <- function(key) {
  sub("^MT?-", "MT-", as.character(key), ignore.case = TRUE)
}

# TRUE for each key VEP sent a result for. VEP sends no element, and no
# error, for a variant on a chromosome it does not know or with a symbolic
# allele such as <DEL>, as long as another variant in the request gets one.
# An allele of "*" comes back as an element whose consequence is "?" and
# nothing else, which is no result either. A request in which no variant gets
# an element is answered HTTP 400, and never reaches this function.
vep_answered <- function(body, keys) {
  read <- Filter(
    function(element) {
      !identical(chr_at(element, "most_severe_consequence"), "?")
    },
    body
  )
  seen <- unlist(lapply(read, vep_element_keys), use.names = FALSE)
  vep_match_key(keys) %in% vep_match_key(seen)
}

# The `detail` of a result that some rows are empty in, NULL when every row
# was answered. `status` is the status of each row, `unsent` marks the rows
# vep_hg19_chrm() held back, and `failed` marks the rows whose request failed.
vep_rows_detail <- function(status, unsent, failed) {
  total <- length(status)
  parts <- character()
  missing <- sum(status == "no_data" & !unsent & !failed)
  if (missing > 0) {
    parts <- c(
      parts,
      paste0(
        "VEP gave no result for ",
        missing,
        " of ",
        total,
        " variants. It does that for a variant it cannot read, such as one ",
        "on a chromosome it does not know or with an allele of `*`."
      )
    )
  }
  if (any(unsent)) {
    parts <- c(
      parts,
      paste0(
        sum(unsent),
        " of ",
        total,
        " variants were not sent. ",
        VEP_HG19_CHRM_NOTE
      )
    )
  }
  if (any(failed)) {
    counts <- table(status[failed])
    parts <- c(
      parts,
      paste0(
        sum(failed),
        " of ",
        total,
        " variants were in a request that failed (",
        paste0(names(counts), ": ", counts, collapse = ", "),
        ")."
      )
    )
  }
  if (length(parts) == 0) NULL else paste(parts, collapse = " ")
}

# The key carried by the echoed input line. VEP hands back the
# `chrom pos . ref alt . . .` string it was sent, unchanged, so this is the
# one identity that survives left-trimming and renumbering of an indel.
vep_input_key <- function(input) {
  if (biohttp::is_blank(input)) {
    return(NA_character_)
  }
  parts <- strsplit(trimws(as.character(input)), "[[:space:]]+")[[1]]
  if (length(parts) < 5) {
    return(NA_character_)
  }
  vep_key(parts[1], parts[2], parts[4], parts[5])
}

# Every key a VEP element can be matched on, most reliable first: the echoed
# input, then the normalised vcf_string, then the key rebuilt from the
# reported coordinates. The last is wrong for an indel, which VEP renumbers
# (see vep_parse_batch()), and is kept only for a response that carries
# neither of the others.
vep_element_keys <- function(element) {
  vcf <- biohttp::pluck_at(element, "vcf_string", default = NA_character_)
  if (!is.na(vcf)) {
    vcf_parts <- strsplit(as.character(vcf), "-", fixed = TRUE)[[1]]
    vcf <- if (length(vcf_parts) == 4) {
      do.call(vep_key, as.list(vcf_parts))
    } else {
      NA_character_
    }
  }
  keys <- c(
    vep_input_key(biohttp::pluck_at(element, "input")),
    vcf,
    vep_element_key(element)
  )
  unique(keys[!is.na(keys)])
}

# The key rebuilt from what a VEP element reports about itself. Right for an
# SNV, wrong for an indel, so it is the last resort in vep_element_keys().
vep_element_key <- function(element) {
  alleles <- strsplit(
    biohttp::pluck_at(element, "allele_string", default = "/"),
    "/",
    fixed = TRUE
  )[[1]]
  vep_key(
    biohttp::pluck_at(element, "seq_region_name", default = NA_character_),
    biohttp::pluck_at(element, "start", default = NA_integer_),
    alleles[1] %||% NA_character_,
    alleles[length(alleles)] %||% NA_character_
  )
}

#' Choose which transcript to report for a variant
#'
#' Needs no network. A variant hits many transcripts and only one row can be
#' reported.
#'
#' The order is the MANE transcripts first, because those are the community's
#' designated representative transcripts; then whichever transcript carries the
#' variant's most severe consequence; then the first VEP listed. Taking the
#' first outright reports an arbitrary transcript, often a non-coding one, which
#' makes the consequence look milder than it is.
#'
#' @section MANE Select:
#' A variant can fall in the MANE Select transcripts of two genes, for example
#' inside one gene and downstream of its neighbor. The MANE Select transcript
#' with the most severe consequence wins then, in the severity order of the
#' Ensembl consequence table
#' (<https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html>),
#' and a tie keeps the first listed. VEP lists transcripts by id, so the first
#' MANE Select transcript is often the neighbor's `downstream_gene_variant`.
#'
#' @section MANE Plus Clinical:
#' Some genes have a MANE Plus Clinical transcript beside MANE Select, for
#' clinical variants that MANE Select alone cannot report. It replaces the
#' MANE Select pick only when both of these hold:
#'
#' * the variant lies outside the coding sequence of the MANE Select
#'   transcript: in a UTR, an intron, a splice site or splice region in an
#'   intron, a non-coding exon, upstream, downstream and so on;
#' * the MANE Plus Clinical consequence is more severe.
#'
#' Whether a variant is inside the coding sequence of a transcript is read
#' from the transcript's own entry. VEP gives a position in the coding
#' sequence, `cds_start` or `cds_end`, to every consequence that touches it,
#' and only one of the two to a deletion that runs across an exon edge. An
#' entry with either field is inside. An entry with neither is also inside
#' when one of its terms is a term only a coding sequence change gets:
#' `stop_gained`, `frameshift_variant`, `stop_lost`, `start_lost`,
#' `inframe_insertion`, `inframe_deletion`, `missense_variant`,
#' `protein_altering_variant`, `incomplete_terminal_codon_variant`,
#' `start_retained_variant`, `stop_retained_variant`, `synonymous_variant`
#' or `coding_sequence_variant`. That second test reads an element that was
#' saved without the position fields the same way. The rank of the MANE
#' Select term does not decide this: `splice_region_variant` ranks ahead of
#' `coding_sequence_variant` and can be an intron position.
#'
#' So `12-25215521-G-A`, in exon 4A of KRAS, is reported as `stop_gained` on
#' the MANE Plus Clinical transcript, because it is an `intron_variant` on
#' MANE Select. `3-38579495-G-A` in SCN5A is reported as `stop_gained` on the
#' MANE Plus Clinical transcript, because on MANE Select it is a
#' `splice_region_variant` in an intron. `9-21994300-A-T`, in exon 1 beta of
#' CDKN2A, is reported as `missense_variant` on the MANE Plus Clinical
#' transcript of CDKN2A, because the only MANE Select transcript at the site
#' is upstream of CDKN2B-AS1.
#'
#' A variant that is coding on MANE Select stays there, however severe the
#' MANE Plus Clinical consequence is. In exon 2 of CDKN2A the two transcripts
#' read the same bases in two reading frames, and `9-21971098-C-A` is
#' `synonymous_variant` on MANE Select and `stop_gained` on MANE Plus
#' Clinical. The row is the MANE Select one.
#'
#' When a variant hits no MANE Select transcript, the MANE Plus Clinical
#' transcripts are ranked among themselves the same way, and the winner is
#' reported ahead of any transcript that is not MANE.
#'
#' @section GRCh37:
#' MANE exists on GRCh38 only, so a GRCh37 result carries neither field. Among
#' the transcripts that carry the most severe consequence, the canonical one
#' is reported when VEP marks one, and the first listed otherwise.
#' [vep_variants()] and [vep_variants_all()] ask for the canonical mark on
#' GRCh37. A GRCh38 result is not chosen by the canonical mark.
#'
#' @param element One parsed VEP result element.
#'
#' @return One transcript consequence, or `NULL` when there are none.
#'
#' @inherit vep_variants references
#'
#' @examples
#' element <- list(
#'   most_severe_consequence = "missense_variant",
#'   transcript_consequences = list(
#'     list(consequence_terms = list("intron_variant")),
#'     list(consequence_terms = list("missense_variant"), mane_select = "NM_1")
#'   )
#' )
#' vep_pick_transcript(element)$mane_select
#'
#' @export
vep_pick_transcript <- function(element) {
  consequences <- biohttp::pluck_at(element, "transcript_consequences")
  if (is.null(consequences) || length(consequences) == 0) {
    return(NULL)
  }
  select <- vep_most_severe(Filter(
    function(tc) !is.null(tc$mane_select),
    consequences
  ))
  plus_clinical <- vep_most_severe(Filter(
    function(tc) is.null(tc$mane_select) && !is.null(tc$mane_plus_clinical),
    consequences
  ))
  if (!is.null(select) && !is.null(plus_clinical)) {
    # MANE Plus Clinical takes over only from a MANE Select consequence that
    # lies outside the coding sequence. Two MANE transcripts of a gene can
    # read the same bases in two reading frames, as in exon 2 of CDKN2A, and
    # ranking the two by severity alone moves a variant that is coding on
    # MANE Select onto the other frame.
    more_severe <- vep_consequence_rank(plus_clinical) <
      vep_consequence_rank(select)
    if (more_severe && !vep_in_coding_sequence(select)) {
      return(plus_clinical)
    }
  }
  if (!is.null(select) || !is.null(plus_clinical)) {
    return(select %||% plus_clinical)
  }
  severe <- Filter(
    function(tc) {
      isTRUE(
        biohttp::pluck_at(element, "most_severe_consequence") %in%
          (tc$consequence_terms %||% "")
      )
    },
    consequences
  )
  if (length(severe) > 0) {
    # GRCh37 has no MANE, so the canonical transcript stands in for it there.
    if (identical(chr_at(element, "assembly_name"), "GRCh37")) {
      canonical <- Filter(
        function(tc) identical(num_at(tc, "canonical"), 1),
        severe
      )
      if (length(canonical) > 0) {
        return(canonical[[1]])
      }
    }
    return(severe[[1]])
  }
  consequences[[1]]
}

# The terms VEP gives only to a change inside a coding sequence.
VEP_CODING_TERMS <- c(
  "stop_gained",
  "frameshift_variant",
  "stop_lost",
  "start_lost",
  "inframe_insertion",
  "inframe_deletion",
  "missense_variant",
  "protein_altering_variant",
  "incomplete_terminal_codon_variant",
  "start_retained_variant",
  "stop_retained_variant",
  "synonymous_variant",
  "coding_sequence_variant"
)

# TRUE when a transcript consequence touches the coding sequence of its
# transcript. VEP sends cds_start and cds_end for one that does. A deletion
# across an exon edge has one end in the intron and carries only the other
# field, so either field counts. The terms are a second reading of the same
# fact, for an element saved without the position fields.
#
# The rank of the term is no test for this. splice_acceptor_variant,
# splice_donor_variant and splice_region_variant rank ahead of
# coding_sequence_variant. The first two are intron positions, and the third
# can be one.
vep_in_coding_sequence <- function(tc) {
  !is.null(tc$cds_start) ||
    !is.null(tc$cds_end) ||
    any(unlist(tc$consequence_terms) %in% VEP_CODING_TERMS)
}

# The most severe of a set of transcripts, the first listed on a tie. NULL
# for an empty set.
vep_most_severe <- function(transcripts) {
  if (length(transcripts) == 0) {
    return(NULL)
  }
  rank <- vapply(transcripts, vep_consequence_rank, integer(1))
  transcripts[[which.min(rank)]]
}

# The SO consequence terms VEP reports, most severe first, as the Ensembl
# consequence table orders them:
# https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html
vep_consequence_order <- function() {
  c(
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
    "transcript_amplification",
    "feature_elongation",
    "feature_truncation",
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
    "protein_altering_variant",
    "splice_donor_5th_base_variant",
    "splice_region_variant",
    "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant",
    "incomplete_terminal_codon_variant",
    "start_retained_variant",
    "stop_retained_variant",
    "synonymous_variant",
    "coding_sequence_variant",
    "mature_miRNA_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant",
    "intron_variant",
    "NMD_transcript_variant",
    "non_coding_transcript_variant",
    "coding_transcript_variant",
    "upstream_gene_variant",
    "downstream_gene_variant",
    "TFBS_ablation",
    "TFBS_amplification",
    "TF_binding_site_variant",
    "regulatory_region_ablation",
    "regulatory_region_amplification",
    "regulatory_region_variant",
    "intergenic_variant",
    "sequence_variant"
  )
}

# Position of a transcript's most severe term in vep_consequence_order().
# A transcript with no known term ranks after every known one, so it never
# beats a transcript whose consequence is known.
vep_consequence_rank <- function(tc) {
  order <- vep_consequence_order()
  rank <- match(unlist(tc$consequence_terms %||% list()), order)
  rank <- rank[!is.na(rank)]
  if (length(rank) == 0) {
    return(length(order) + 1L)
  }
  min(rank)
}

# VEP writes "?" as the consequence of an allele it cannot read, such as "*".
# That is no consequence term, so it becomes NA.
vep_consequence_term <- function(term) {
  term <- as.character(term)
  term[term %in% "?"] <- NA_character_
  term
}

# The REVEL score of the picked transcript. VEP attaches REVEL to some
# transcripts of a gene and leaves it off others. For BRAF V600E the score is
# on ENST00000288602 and not on the MANE Select transcript, ENST00000646891.
# A REVEL score belongs to one amino acid change at one site, so when the
# picked transcript has none, the score of another transcript of the same
# gene with the same amino acid change is the score of this one too.
vep_revel <- function(picked, element) {
  own <- num_at(picked, "revel")
  gene <- chr_at(picked, "gene_id")
  amino_acids <- chr_at(picked, "amino_acids")
  if (!is.na(own) || is.na(gene) || is.na(amino_acids)) {
    return(own)
  }
  for (tc in biohttp::pluck_at(element, "transcript_consequences")) {
    other <- num_at(tc, "revel")
    same <- identical(chr_at(tc, "gene_id"), gene) &&
      identical(chr_at(tc, "amino_acids"), amino_acids)
    if (same && !is.na(other)) {
      return(other)
    }
  }
  NA_real_
}

#' Turn one VEP element into a table row
#'
#' Needs no network.
#'
#' @section AlphaMissense is nested:
#' It is at `transcript_consequences[].alphamissense$am_pathogenicity`, per
#' transcript. There is nothing at the top level. A read hoisted out of the
#' transcript gets `NA` everywhere, which looks as if the API does not serve
#' the score.
#'
#' @section Optional columns:
#' `hgvsc`, `hgvsp`, `canonical`, `cadd_phred`, `cadd_raw`, `revel`, the
#' `spliceai_*` scores and `lof` are only populated when the matching flag was
#' requested, see [vep_default_options()]. Otherwise they are `NA`. VEP marks
#' only the canonical transcript, so `canonical` is `TRUE` on that transcript
#' and `NA` everywhere else, including when the flag was never asked.
#' `spliceai_max` is the largest of the four SpliceAI delta scores.
#'
#' VEP attaches REVEL to some transcripts of a gene and leaves it off others,
#' the MANE Select transcript among them for BRAF V600E. When the reported
#' transcript has no REVEL score, `revel` is the score of another transcript
#' of the same gene with the same `amino_acids`, which is the same amino acid
#' change at the same site.
#'
#' @section MANE columns:
#' `mane` is the MANE Select id of the reported transcript, and
#' `mane_plus_clinical` is its MANE Plus Clinical id. A transcript is one or
#' the other, so at most one of the two is filled, and both are `NA` for a
#' transcript that is neither. See [vep_pick_transcript()].
#'
#' @section An allele VEP cannot read:
#' VEP answers `"?"` as the consequence of an allele such as `*`.
#' `consequence` is `NA` for it, and [vep_variants()] and [vep_variants_all()]
#' count the variant among those VEP gave no result for.
#'
#' @param element One parsed VEP result element.
#'
#' @return A one-row tibble.
#'
#' @inherit vep_variants references
#'
#' @examples
#' element <- list(
#'   most_severe_consequence = "missense_variant",
#'   transcript_consequences = list(list(
#'     gene_symbol = "BRAF", consequence_terms = list("missense_variant"),
#'     alphamissense = list(am_pathogenicity = 0.99, am_class = "pathogenic")
#'   ))
#' )
#' vep_parse_element(element)
#'
#' @export
vep_parse_element <- function(element) {
  # Named `picked` instead of `transcript` because tibble() exposes each
  # column to the arguments after it, and a `transcript` column is defined
  # below. A local of the same name would be shadowed by the column halfway
  # through the call and every later field would read off a string.
  picked <- vep_pick_transcript(element)
  if (is.null(picked)) {
    out <- vep_empty_row()
    out$consequence <- vep_consequence_term(
      chr_at(element, "most_severe_consequence")
    )
    return(out)
  }
  spliceai <- biohttp::pluck_at(picked, "spliceai")
  spliceai_scores <- c(
    num_at(spliceai, "DS_AG"),
    num_at(spliceai, "DS_AL"),
    num_at(spliceai, "DS_DG"),
    num_at(spliceai, "DS_DL")
  )
  tibble::tibble(
    gene = chr_at(picked, "gene_symbol"),
    consequence = vep_consequence_term(
      (picked$consequence_terms %||%
        list(biohttp::pluck_at(element, "most_severe_consequence")))[[1]]
    ),
    mane = chr_at(picked, "mane_select"),
    impact = chr_at(picked, "impact"),
    exon = chr_at(picked, "exon"),
    # protein_start can be a range for an indel; the start is what positions a
    # residue marker.
    protein_pos = suppressWarnings(
      as.integer(biohttp::pluck_at(picked, "protein_start", default = NA))
    ),
    sift = chr_at(picked, "sift_prediction"),
    polyphen = chr_at(picked, "polyphen_prediction"),
    # Nested, per transcript. Do not hoist this.
    alphamissense = num_at(
      biohttp::pluck_at(picked, "alphamissense"),
      "am_pathogenicity"
    ),
    alphamissense_class = chr_at(
      biohttp::pluck_at(picked, "alphamissense"),
      "am_class"
    ),
    transcript = chr_at(picked, "transcript_id"),
    gene_id = chr_at(picked, "gene_id"),
    biotype = chr_at(picked, "biotype"),
    hgvsc = chr_at(picked, "hgvsc"),
    hgvsp = chr_at(picked, "hgvsp"),
    # VEP sends canonical: 1 on the canonical transcript and nothing on the
    # others, so absence cannot tell "not canonical" from "not asked".
    canonical = if (identical(num_at(picked, "canonical"), 1)) TRUE else NA,
    codons = chr_at(picked, "codons"),
    amino_acids = chr_at(picked, "amino_acids"),
    cadd_phred = num_at(picked, "cadd_phred"),
    cadd_raw = num_at(picked, "cadd_raw"),
    revel = vep_revel(picked, element),
    spliceai_ds_ag = spliceai_scores[[1]],
    spliceai_ds_al = spliceai_scores[[2]],
    spliceai_ds_dg = spliceai_scores[[3]],
    spliceai_ds_dl = spliceai_scores[[4]],
    spliceai_max = if (all(is.na(spliceai_scores))) {
      NA_real_
    } else {
      max(spliceai_scores, na.rm = TRUE)
    },
    lof = chr_at(picked, "lof"),
    mane_plus_clinical = chr_at(picked, "mane_plus_clinical")
  )
}

vep_empty_row <- function() {
  tibble::tibble(
    gene = NA_character_,
    consequence = NA_character_,
    mane = NA_character_,
    impact = NA_character_,
    exon = NA_character_,
    protein_pos = NA_integer_,
    sift = NA_character_,
    polyphen = NA_character_,
    alphamissense = NA_real_,
    alphamissense_class = NA_character_,
    transcript = NA_character_,
    gene_id = NA_character_,
    biotype = NA_character_,
    hgvsc = NA_character_,
    hgvsp = NA_character_,
    canonical = NA,
    codons = NA_character_,
    amino_acids = NA_character_,
    cadd_phred = NA_real_,
    cadd_raw = NA_real_,
    revel = NA_real_,
    spliceai_ds_ag = NA_real_,
    spliceai_ds_al = NA_real_,
    spliceai_ds_dg = NA_real_,
    spliceai_ds_dl = NA_real_,
    spliceai_max = NA_real_,
    lof = NA_character_,
    mane_plus_clinical = NA_character_
  )
}

# The alternate allele as VEP reports it after trimming: "C" for an SNV, "A"
# for an insertion sent as T>TA, "-" for a deletion. This is the key VEP uses
# for the per-allele frequencies and clinical significance on a colocated
# variant, so it is read from the element, not rebuilt from the input.
vep_element_allele <- function(element) {
  alleles <- strsplit(
    biohttp::pluck_at(element, "allele_string", default = ""),
    "/",
    fixed = TRUE
  )[[1]]
  if (length(alleles) < 2) NA_character_ else alleles[[length(alleles)]]
}

# The frequency block for the element's allele. VEP keys `frequencies` by
# allele, and a multi-allelic dbSNP record carries one block per allele it
# has frequencies for.
vep_allele_frequencies <- function(record, element) {
  frequencies <- biohttp::pluck_at(record, "frequencies")
  if (is.null(frequencies) || length(frequencies) == 0) {
    return(NULL)
  }
  allele <- vep_element_allele(element)
  if (!is.na(allele) && !is.null(frequencies[[allele]])) {
    return(frequencies[[allele]])
  }
  if (length(frequencies) == 1) {
    return(frequencies[[1]])
  }
  NULL
}

# The largest frequency among the per-population entries of one source, which
# are the keys carrying the source prefix: gnomadg_afr, gnomadg_nfe and so on.
# The bare gnomadg key is the overall frequency and is left out.
vep_max_population_af <- function(frequencies, prefix) {
  if (is.null(frequencies)) {
    return(NA_real_)
  }
  keys <- names(frequencies)
  keys <- keys[startsWith(keys, prefix)]
  values <- suppressWarnings(as.numeric(unlist(frequencies[keys])))
  values <- values[!is.na(values)]
  if (length(values) == 0) NA_real_ else max(values)
}

# Clinical significance for the element's allele. `clin_sig_allele` is the
# per-allele form, "C:pathogenic;T:benign", and is what separates the alleles
# of a multi-allelic site. A deletion's allele is "-" and its prefix in that
# string is empty. `clin_sig` is the union over all alleles and is read only
# when the per-allele form is absent. When the per-allele form is there but
# has no entry for this allele, the answer is NA: the union belongs to the
# alleles that are listed, and reading it would hand their significance to
# an allele ClinVar has no entry for.
vep_clin_sig <- function(record, element) {
  per_allele <- chr_at(record, "clin_sig_allele")
  if (is.na(per_allele) || !nzchar(per_allele)) {
    all <- unique(as.character(unlist(
      biohttp::pluck_at(record, "clin_sig", default = list()),
      use.names = FALSE
    )))
    return(if (length(all) == 0) NA_character_ else paste(all, collapse = ";"))
  }
  allele <- vep_element_allele(element)
  if (is.na(allele)) {
    return(NA_character_)
  }
  prefix <- if (identical(allele, "-")) "" else allele
  entries <- strsplit(per_allele, ";", fixed = TRUE)[[1]]
  mine <- vapply(
    entries,
    function(entry) {
      pair <- regmatches(
        entry,
        regexpr(":", entry, fixed = TRUE),
        invert = TRUE
      )[[1]]
      if (length(pair) == 2 && identical(pair[[1]], prefix)) {
        pair[[2]]
      } else {
        NA_character_
      }
    },
    character(1),
    USE.NAMES = FALSE
  )
  mine <- unique(mine[!is.na(mine)])
  if (length(mine) == 0) NA_character_ else paste(mine, collapse = ";")
}

#' Turn the colocated variants of a VEP element into a table row
#'
#' Needs no network. A VEP element lists the known variants at the same site
#' under `colocated_variants`: the dbSNP record, and COSMIC and HGMD entries
#' beside it. The dbSNP record is the one carrying population frequencies and
#' clinical significance, so that is the record read. When several dbSNP records
#' are listed, the one with frequencies wins.
#'
#' Frequencies are only present when `af`, `af_gnomade` or `af_gnomadg` was
#' requested, see [vep_default_options()]. `gnomadg_af_max` and
#' `gnomade_af_max` are the largest per-population frequency of that source,
#' which is what a rarity filter wants instead of the overall frequency.
#' `clin_sig` is the significance of the element's own allele where VEP
#' reports it per allele, so the alleles of a multi-allelic site do not share
#' one answer. When the per-allele form lists other alleles but not this one,
#' `clin_sig` is `NA`. VEP's `clin_sig` field, the union over all alleles, is
#' read only when there is no per-allele form at all.
#'
#' @param element One parsed VEP result element.
#'
#' @return A one-row tibble of `rsid`, `gnomadg_af`, `gnomade_af`,
#'   `gnomadg_af_max`, `gnomade_af_max`, and `clin_sig`, all `NA` when the
#'   element has no dbSNP record.
#'
#' @inherit vep_variants references
#'
#' @examples
#' element <- list(
#'   allele_string = "G/C",
#'   colocated_variants = list(list(
#'     id = "rs1042522",
#'     frequencies = list(C = list(gnomadg = 0.62, gnomadg_afr = 0.38)),
#'     clin_sig = list("benign")
#'   ))
#' )
#' vep_parse_colocated(element)
#'
#' @export
vep_parse_colocated <- function(element) {
  colocated <- biohttp::pluck_at(element, "colocated_variants")
  if (is.null(colocated) || length(colocated) == 0) {
    return(vep_empty_colocated())
  }
  ids <- vapply(colocated, function(record) chr_at(record, "id"), character(1))
  dbsnp <- colocated[!is.na(ids) & grepl("^rs[0-9]+$", ids)]
  if (length(dbsnp) == 0) {
    return(vep_empty_colocated())
  }
  with_frequencies <- Filter(
    function(record) !is.null(record$frequencies),
    dbsnp
  )
  record <- if (length(with_frequencies) > 0) {
    with_frequencies[[1]]
  } else {
    dbsnp[[1]]
  }
  frequencies <- vep_allele_frequencies(record, element)
  tibble::tibble(
    rsid = chr_at(record, "id"),
    gnomadg_af = num_at(frequencies, "gnomadg"),
    gnomade_af = num_at(frequencies, "gnomade"),
    gnomadg_af_max = vep_max_population_af(frequencies, "gnomadg_"),
    gnomade_af_max = vep_max_population_af(frequencies, "gnomade_"),
    clin_sig = vep_clin_sig(record, element)
  )
}

vep_empty_colocated <- function() {
  tibble::tibble(
    rsid = NA_character_,
    gnomadg_af = NA_real_,
    gnomade_af = NA_real_,
    gnomadg_af_max = NA_real_,
    gnomade_af_max = NA_real_,
    clin_sig = NA_character_
  )
}

#' Turn a VEP batch response into a table
#'
#' Needs no network. One row per requested variant, in the order asked.
#'
#' @section Matching results to inputs:
#' VEP does not promise that results come back in the order they were sent.
#' Zipping the response onto the input by index therefore assigns consequences
#' to the wrong variants, silently. Elements are matched on the key built from
#' the echoed `input` line, which is the exact string that was sent.
#'
#' @section Indels are renumbered:
#' VEP left-trims and renumbers an indel, so the `start` and `allele_string` it
#' reports do not rebuild the key the caller asked with. An insertion sent as
#' `1 55516888 . T TA . . .` comes back as start 55516889 and `-/A`, and a
#' delins can come back re-anchored in `vcf_string` too. The echoed `input` is
#' the identity that survives, so it is matched first, then `vcf_string`, and
#' the rebuilt key only for a response carrying neither.
#'
#' @section The mitochondrion:
#' [vep_region()] sends the mitochondrion as `MT`, and VEP echoes `MT`. A key
#' that starts with `M`, from a `chrom` of `M` or `chrM`, is matched to that
#' result, and the `key` column keeps the form the caller gave.
#'
#' @param body A parsed VEP response, an array of elements.
#' @param keys Variant keys from [vep_key()], in the order asked.
#'
#' @return A tibble with one row per entry in `keys`: a `key` column, the
#'   columns of [vep_parse_element()], then those of [vep_parse_colocated()],
#'   with `mane_plus_clinical` as the last column. A key VEP sent no element
#'   for gets a row of `NA`.
#'
#' @inherit vep_variants references
#'
#' @export
vep_parse_batch <- function(body, keys) {
  by_key <- list()
  for (element in body) {
    row <- cbind(vep_parse_element(element), vep_parse_colocated(element))
    for (key in vep_match_key(vep_element_keys(element))) {
      # First identity wins. The rebuilt key of an indel is a different string
      # from any real input, so it never shadows a correct match.
      if (is.null(by_key[[key]])) {
        by_key[[key]] <- row
      }
    }
  }
  rows <- lapply(keys, function(key) {
    row <- by_key[[vep_match_key(key)]] %||%
      cbind(vep_empty_row(), vep_empty_colocated())
    cbind(tibble::tibble(key = as.character(key)), row)
  })
  out <- tibble::as_tibble(do.call(rbind, rows))
  # mane_plus_clinical goes after the colocated columns, so every column a
  # caller may read by position keeps its place.
  out[c(setdiff(names(out), "mane_plus_clinical"), "mane_plus_clinical")]
}

#' Consequence predictions for many variants
#'
#' @param chrom,pos,ref,alt Variant components, all the same length. Unequal
#'   lengths are refused with an error before any request, instead of being
#'   recycled into variants nobody asked for.
#' @param options A named list of VEP request flags. See
#'   [vep_default_options()] for the supported flags and what each one adds to
#'   the result.
#' @param assembly The assembly the positions are on, `"GRCh38"` (the default)
#'   or `"GRCh37"`. `"hg38"` and `"hg19"` mean the same two, and case does not
#'   count. A position does not say which assembly it is on, so a GRCh37
#'   position sent as GRCh38 is annotated as whatever sits there on GRCh38,
#'   with no error. See the GRCh37 section.
#' @param ... Passed to [biohttp::post_json()], for example `throttle`.
#'
#' @section Variants VEP cannot read:
#' VEP sends no element for a variant on a chromosome it does not know, or
#' with a symbolic allele such as `<DEL>`. It sends no error for it either, as
#' long as another variant in the request gets an element. For an allele of
#' `*` it sends an element whose consequence is `"?"` and nothing else. In
#' both cases the variant keeps its row, filled with `NA`, and `detail` says
#' how many variants VEP gave no result for.
#'
#' When no variant in the request gets an element, VEP answers HTTP 400 and
#' the result is an `error` envelope. A call with one variant on an unknown
#' chromosome ends that way.
#'
#' @section GRCh37:
#' MANE exists on GRCh38 only, so on GRCh37 `mane` and `mane_plus_clinical`
#' are `NA`. The row reports the canonical transcript when it carries the
#' variant's most severe consequence, and otherwise the first transcript VEP
#' lists with that consequence, see [vep_pick_transcript()]. For that,
#' `canonical = 1` is added to `options` on GRCh37 unless `options` already
#' has a `canonical` entry, so the `canonical` column is filled.
#'
#' On GRCh37 the mitochondrion has to be written `MT`. Ensembl's GRCh37 `MT`
#' is the rCRS sequence (NC_012920). The `chrM` of UCSC hg19 is an older
#' sequence (NC_001807) with other coordinates, so a variant written `chrM` or
#' `M` is not sent: it keeps its row, filled with `NA`, and `detail` gives the
#' reason. When every variant is one of those, the result is `no_data`. On
#' GRCh38 all three names mean the same sequence and are sent as `MT`.
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per variant,
#'   in the order asked. See [vep_parse_batch()]. `detail` is set when a row
#'   is empty because VEP gave no result for it or because it was not sent.
#'
#' @references
#' McLaren et al. (2016). The Ensembl Variant Effect Predictor.
#' Genome Biology 17, 122. \doi{10.1186/s13059-016-0974-4}
#'
#' Service documentation: <https://rest.ensembl.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(vep_variants("7", 140753336, "A", "T"))
#' biohttp::body_or_null(vep_variants(
#'   "7", 140753336, "A", "T",
#'   options = c(vep_default_options(), list(af_gnomadg = 1, CADD = 1))
#' ))
#' }
#'
#' @export
vep_variants <- function(
  chrom,
  pos,
  ref,
  alt,
  options = vep_default_options(),
  assembly = c("GRCh38", "GRCh37"),
  ...
) {
  assembly <- vep_assembly(assembly)
  vep_check_lengths(chrom, pos, ref, alt)
  n <- length(chrom)
  if (n == 0) {
    return(biohttp::status_no_data(
      source = "VEP",
      detail = "no variants were supplied"
    ))
  }
  if (n > VEP_BATCH) {
    stop(
      "VEP accepts at most ",
      VEP_BATCH,
      " variants per request, not ",
      n,
      call. = FALSE
    )
  }
  query <- vep_query_string(vep_assembly_options(options, assembly))
  unsent <- vep_hg19_chrm(chrom, assembly)
  if (all(unsent)) {
    return(biohttp::status_no_data(
      source = "VEP",
      detail = VEP_HG19_CHRM_NOTE
    ))
  }
  regions <- vep_region(chrom, pos, ref, alt)[!unsent]
  keys <- vep_key(chrom, pos, ref, alt)
  # A variant that was not sent has no key to match, so it cannot pick up the
  # result of the same position written as MT.
  sent_keys <- replace(keys, unsent, NA_character_)
  res <- biohttp::post_json(
    # The defaults include vcf_string=1, which makes VEP report the normalised
    # variant alongside the echoed input, the second identity results are
    # matched on.
    paste0(vep_url(assembly), "?", query),
    # unname() is load-bearing: a named list serialises as a JSON object and VEP
    # answers 500. The value has to be a JSON array.
    body = list(variants = unname(as.list(regions))),
    source = "VEP",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  data <- vep_parse_batch(res$data, sent_keys)
  data$key <- keys
  status <- ifelse(vep_answered(res$data, sent_keys), "ok", "no_data")
  biohttp::envelope(
    "ok",
    data = data,
    source = "VEP",
    http = res$http,
    detail = vep_rows_detail(status, unsent, rep(FALSE, n))
  )
}

#' Consequence predictions for any number of variants
#'
#' [vep_variants()] refuses more than the 200 VEP accepts per POST. This
#' chunks the input at `chunk_size` and dispatches the chunks through
#' [biohttp::post_json_many()], so a variant table of any length takes a
#' handful of requests and needs no loop at the call site.
#'
#' @section Failed chunks:
#' Each chunk's envelope is checked on its own. A chunk that failed gives a row
#' of `NA` per variant, with the envelope status in `status`, and the chunks
#' that succeeded are parsed as usual. Partial failure is common across many
#' requests, and failing the whole call would throw away the answers that did
#' arrive. `detail` says how many variants were in a request that failed, with
#' the statuses. The first failing envelope comes back only when every chunk
#' failed,
#' so an outage still reads as one.
#'
#' @section Sorted and deduplicated before chunking:
#' The input is put in genome order, and a repeated variant is sent once,
#' before it is split into chunks. The return is still one row per input, in
#' input order, and every copy of a repeated variant carries the same answer.
#' Fewer requests go out: duplicates, such as those from splitting
#' multi-allelic sites, cost no extra request, and a stable chunk order lets
#' the per-chunk cache in `biohttp` hit between two calls that share a
#' background.
#'
#' @section Variants VEP cannot read:
#' VEP sends no element for a variant on a chromosome it does not know, or
#' with a symbolic allele such as `<DEL>`. It sends no error for it either, as
#' long as another variant in the chunk gets an element. For an allele of `*`
#' it sends an element whose consequence is `"?"` and nothing else. In both
#' cases the variant keeps its row, filled with `NA`, with status `"no_data"`,
#' and `detail` says how many variants VEP gave no result for.
#'
#' When no variant in a chunk gets an element, VEP answers HTTP 400 and the
#' chunk is a failed one, see the section on failed chunks.
#'
#' @inheritSection vep_variants GRCh37
#'
#' @inheritParams vep_variants
#' @param chunk_size Variants per request, at most `VEP_BATCH` (200).
#' @param throttle A throttle spec passed to [biohttp::post_json_many()].
#'   Defaults to [vep_default_throttle()]; pass `NULL` to disable pacing.
#' @param ... Passed to [biohttp::post_json_many()], for example
#'   `max_active`.
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per
#'   variant, in the order asked: the columns of [vep_parse_batch()] plus
#'   `status`. `status` is `"ok"` for a variant VEP sent a result for,
#'   `"no_data"` for a variant in an answered chunk that VEP gave no result
#'   for and for a GRCh37 variant on `chrM` or `M`, which is not sent, and the
#'   failing envelope's status for a variant whose chunk failed. `detail`
#'   counts the rows of each kind that is not `"ok"`.
#'
#' @inherit vep_variants references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(vep_variants_all(
#'   c("7", "17"),
#'   c(140753336, 7676154),
#'   c("A", "G"),
#'   c("T", "C")
#' ))
#' }
#'
#' @export
vep_variants_all <- function(
  chrom,
  pos,
  ref,
  alt,
  chunk_size = VEP_BATCH,
  options = vep_default_options(),
  throttle = vep_default_throttle(),
  assembly = c("GRCh38", "GRCh37"),
  ...
) {
  assembly <- vep_assembly(assembly)
  vep_check_lengths(chrom, pos, ref, alt)
  n <- length(chrom)
  if (n == 0) {
    return(biohttp::status_no_data(
      source = "VEP",
      detail = "no variants were supplied"
    ))
  }
  if (chunk_size < 1 || chunk_size > VEP_BATCH) {
    stop(
      "chunk_size has to be between 1 and ",
      VEP_BATCH,
      ", the VEP limit per request",
      call. = FALSE
    )
  }
  # The query string is built once, before any request, so a refused option
  # such as dbNSFP stops the call before anything goes over the wire.
  url <- paste0(
    vep_url(assembly),
    "?",
    vep_query_string(vep_assembly_options(options, assembly))
  )
  unsent <- vep_hg19_chrm(chrom, assembly)
  if (all(unsent)) {
    return(biohttp::status_no_data(
      source = "VEP",
      detail = VEP_HG19_CHRM_NOTE
    ))
  }
  regions <- vep_region(chrom, pos, ref, alt)
  keys <- vep_key(chrom, pos, ref, alt)
  # M, chrM and MT name one sequence on GRCh38 and are sent as MT, so a
  # variant written two of those ways is one variant here. A variant that is
  # not sent has no key to match.
  match_keys <- replace(vep_match_key(keys), unsent, NA_character_)

  # Original indices, reordered to genome order and reduced to one per
  # distinct key. Everything from here dispatches over this set; the input
  # order is restored only at the very end.
  dispatch_order <- vep_sort_order(chrom, pos, ref, alt)
  dispatch_order <- dispatch_order[!unsent[dispatch_order]]
  dispatch_order <- dispatch_order[!duplicated(match_keys[dispatch_order])]
  dispatch_keys <- match_keys[dispatch_order]

  chunks <- split(
    seq_along(dispatch_order),
    ceiling(seq_along(dispatch_order) / chunk_size)
  )
  bodies <- lapply(chunks, function(rows) {
    # unname() is load-bearing here too. See vep_variants().
    list(variants = unname(as.list(regions[dispatch_order[rows]])))
  })
  results <- biohttp::post_json_many(
    url,
    bodies = bodies,
    source = "VEP",
    throttle = throttle,
    ...
  )
  failed <- Filter(function(res) !isTRUE(res$ok), results)
  if (length(failed) == length(results)) {
    return(failed[[1]])
  }
  parsed <- lapply(seq_along(chunks), function(i) {
    res <- results[[i]]
    chunk_keys <- dispatch_keys[chunks[[i]]]
    if (!isTRUE(res$ok)) {
      rows <- vep_parse_batch(list(), chunk_keys)
      rows$status <- as.character(res$status %||% "error")
      rows$chunk_failed <- TRUE
      return(rows)
    }
    rows <- vep_parse_batch(res$data, chunk_keys)
    rows$status <- ifelse(vep_answered(res$data, chunk_keys), "ok", "no_data")
    rows$chunk_failed <- FALSE
    rows
  })
  by_key <- tibble::as_tibble(do.call(rbind, parsed))

  # Replay the answer for each distinct key onto every original position
  # that asked for it, in the order those positions were asked in. The key
  # column goes back to the form the caller's own vep_key() gives. A variant
  # that was not sent matches nothing and gets a row of NA.
  out <- by_key[match(match_keys, by_key$key), , drop = FALSE]
  out$key <- keys
  out$status[unsent] <- "no_data"
  chunk_failed <- out$chunk_failed %in% TRUE
  out$chunk_failed <- NULL
  biohttp::envelope(
    "ok",
    data = out,
    source = "VEP",
    http = 200L,
    detail = vep_rows_detail(out$status, unsent, chunk_failed)
  )
}
