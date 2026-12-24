# ClinVar: clinical significance, via NCBI E-utilities.
#
# Docs: https://www.ncbi.nlm.nih.gov/books/NBK25500/
#
# Each lookup makes two requests: esearch resolves a term to UIDs, and
# esummary turns them into records. E-utilities has no single-call endpoint,
# so the client makes both and the caller sees one envelope. esummary takes
# up to 200 UIDs in one call, so a term that matches several records costs
# two requests as well.
#
# esearch is a text search, and the first record it lists is often a
# different variant. The help page of clinvar_classification() gives
# examples. With `allele`, the client keeps the record whose own
# `protein_change` field has the change. That field lists the change once per
# transcript ("V600E, V512E, ..."), so it is split and matched as a list.
# Where the field is empty, as for an in-frame deletion, the change in
# brackets at the end of the title is compared whole, never searched for as a
# substring.
#
# An SPDI names one variant, and the text search does not treat it that way.
# It splits the SPDI into words and drops the word "A", so
# NC_000012.12:25245349:C:T (KRAS G12D) lists G12A first. An SPDI is searched
# in the Canonical SPDI field instead. That field lists every haplotype and
# diplotype that holds the variant as well, newest first, so the variant's
# own record is often the last: CYP2C19*2 is behind 35 star-allele records.
# Every record listed is read, up to CLINVAR_SPDI_MAX_RECORDS, and the one
# kept is the record of that variant alone. When there is none, a second
# search counts the records at the position.
#
# The text search reads an HGVS name as loose words too. For
# NM_000152.5:c.-32-13T>G it lists 138 records, any record that holds
# "NM_000152.5" and "c.-32-13T>G" somewhere. So an HGVS name goes through up
# to three searches, the most exact first: the name in the Variant name
# field, which holds the names ClinVar keeps for a record, then the name as a
# quoted phrase in all fields, then the plain words. Only the first list is
# a list of names. All fields include the free text of submissions, where a
# comment on one record can mention another variant, so a record from the
# other two lists is checked against its title. clinvar_hgvs_records() and
# clinvar_pick() have the rules.
#
# The NCBI key goes in the query string, because E-utilities takes `api_key`
# as a parameter and has no header form. A credential in the query string
# would land in the cache key, print with the request, and ride along in the
# URL inside a transport error message. biohttp's `secret_query` argument
# handles all three. It attaches the key at dispatch, so nothing built from
# the request beforehand carries it, and it redacts the value from any
# message built from a failure, in both the raw and the percent-encoded form.

EUTILS_BASE <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# The optional key, read from the environment at call time, not at load,
# so setting it in a running session takes effect without reloading the package.
clinvar_secret_query <- function() {
  key <- Sys.getenv("NCBI_API_KEY")
  if (nzchar(key)) list(api_key = key) else NULL
}

# The documented E-utilities rate: 3 requests a second without a key, 10 with
# one. Supplied as the default throttle so a caller gets it right without
# reading the docs, the way CLINGEN_THROTTLE does for the Allele Registry. It
# is a function, since the rate follows the key and the key is read at call
# time.
clinvar_throttle <- function() {
  per_second <- if (nzchar(Sys.getenv("NCBI_API_KEY"))) 10 else 3
  list(capacity = per_second, fill_time_s = 1)
}

# NCBI asks a caller to say who it is with `tool` and `email` on every
# request, so that a misbehaving client can be contacted before it is blocked.
# Both come from the variables biohttp already builds its User-Agent from, so
# a caller that has identified itself once is identified here too. A blank
# value is left out, not sent empty.
clinvar_identity_query <- function() {
  tool <- Sys.getenv("BIOHTTP_CALLER_IDENTITY", "")
  email <- Sys.getenv("BIOHTTP_CONTACT_EMAIL", "")
  out <- list()
  if (nzchar(tool)) {
    out$tool <- tool
  }
  if (nzchar(email)) {
    out$email <- email
  }
  out
}

# How many UIDs esearch is asked for. This is also its default, and it is sent
# so the limit is visible here. An rsID or an HGVS name matches a handful.
CLINVAR_MAX_RECORDS <- 20L

# How many UIDs a search is asked for when its whole list has to be read:
# the two searches of an SPDI term, and the Variant name search of an HGVS
# name. Such a search lists one record per haplotype or diplotype that holds
# the variant, 36 for CYP2C19*2, and the variant's own record can be the last.
CLINVAR_SPDI_MAX_RECORDS <- 500L

# How many UIDs go in one esummary request. The UIDs travel in the URL, and
# the E-utilities documentation asks for POST above about 200.
CLINVAR_SUMMARY_CHUNK <- 200L

# Three-letter amino acid codes to the one-letter codes ClinVar uses in
# `protein_change`. Ter is a stop, which ClinVar writes as *.
CLINVAR_AMINO_ACIDS <- c(
  ala = "A",
  arg = "R",
  asn = "N",
  asp = "D",
  cys = "C",
  gln = "Q",
  glu = "E",
  gly = "G",
  his = "H",
  ile = "I",
  leu = "L",
  lys = "K",
  met = "M",
  phe = "F",
  pro = "P",
  ser = "S",
  thr = "T",
  trp = "W",
  tyr = "Y",
  val = "V",
  sec = "U",
  pyl = "O",
  ter = "*"
)

# Bring a protein change into the form ClinVar writes: "p.Val600Glu",
# "p.(Val600Glu)" and "v600e" all become "V600E", and any frameshift ends in a
# bare "fs", as in "Q1756fs". A form this does not recognise is returned
# trimmed, and then matches no record.
#
# A frameshift can name its new residue. VEP and VariantValidator write the
# full HGVS form, p.Gln1756ProfsTer74, with the new residue (Pro) before "fs"
# and the stop after it. ClinVar writes Q1756fs. So both patterns take an
# optional residue before "fs" and anything after it, and the residue is
# dropped.
#
# A deletion or a duplication of one residue or a range, p.Phe508del or
# p.Ile507_Phe508del, becomes F508del or I507_F508del.
clinvar_protein_change <- function(allele) {
  x <- gsub("[()]", "", sub("^p\\.", "", trimws(as.character(allele))))
  indel <- clinvar_protein_indel(x)
  if (!is.null(indel)) {
    return(indel)
  }
  three <- regmatches(
    x,
    regexec(
      "^([A-Za-z]{3})([0-9]+)((?:[A-Za-z]{3})?fs.*|[A-Za-z]{3}|\\*)$",
      x,
      perl = TRUE
    )
  )[[1]]
  if (length(three) == 4) {
    from <- CLINVAR_AMINO_ACIDS[tolower(three[[2]])]
    to <- if (grepl("fs", three[[4]], fixed = TRUE)) {
      "fs"
    } else if (three[[4]] == "*") {
      "*"
    } else {
      CLINVAR_AMINO_ACIDS[tolower(three[[4]])]
    }
    if (!anyNA(c(from, to))) {
      return(unname(paste0(from, three[[3]], to)))
    }
  }
  one <- regmatches(
    x,
    regexec("^([A-Za-z])([0-9]+)([A-Za-z]?fs.*|[A-Za-z*])$", x)
  )[[1]]
  if (length(one) == 4) {
    to <- if (grepl("fs", one[[4]], fixed = TRUE)) "fs" else toupper(one[[4]])
    return(paste0(toupper(one[[2]]), one[[3]], to))
  }
  x
}

# A deletion or duplication in either letter form, as ClinVar writes it, or
# NULL for any other change.
clinvar_protein_indel <- function(x) {
  parts <- regmatches(
    x,
    regexec(
      "^([A-Za-z]{1,3})([0-9]+)(?:_([A-Za-z]{1,3})([0-9]+))?(del|dup)$",
      x,
      perl = TRUE
    )
  )[[1]]
  if (length(parts) != 6) {
    return(NULL)
  }
  one_letter <- function(residue) {
    if (nchar(residue) == 1) {
      return(toupper(residue))
    }
    unname(CLINVAR_AMINO_ACIDS[tolower(residue)])
  }
  first <- one_letter(parts[[2]])
  if (is.null(first) || is.na(first)) {
    return(NULL)
  }
  out <- paste0(first, parts[[3]])
  if (nzchar(parts[[4]])) {
    last <- one_letter(parts[[4]])
    if (is.null(last) || is.na(last)) {
      return(NULL)
    }
    out <- paste0(out, "_", last, parts[[5]])
  }
  paste0(out, parts[[6]])
}

# TRUE when an esummary record has `change` as its protein change.
#
# ClinVar leaves `protein_change` empty for an in-frame deletion. BRAF V600E
# lists "V600E, V512E, ..." there, one entry per transcript, but CFTR F508del
# (VCV000007105) has "", and its change is only in the title,
# "NM_000492.3(CFTR):c.1521_1523del (p.Phe508del)". So the protein change in
# brackets at the end of the title is read too, brought into the same form,
# and compared whole.
clinvar_has_protein_change <- function(record, change) {
  listed <- chr_at(record, "protein_change")
  if (!is.na(listed) && nzchar(listed)) {
    if (change %in% trimws(strsplit(listed, ",", fixed = TRUE)[[1]])) {
      return(TRUE)
    }
  }
  title <- chr_at(record, "title")
  in_title <- regmatches(title, regexec("\\((p\\.[^()]+)\\)$", title))[[1]]
  if (length(in_title) != 2) {
    return(FALSE)
  }
  identical(clinvar_protein_change(in_title[[2]]), change)
}

# TRUE when `term` is written as an SPDI: a sequence accession with its
# version, a 0-based position, the deleted bases and the inserted bases. A
# pure insertion or deletion has one empty allele, as in
# NC_000009.12:137813096::C. A chromosome name in place of the accession, as
# in 7:140753336:A:T, is not an SPDI and stays a plain search term.
clinvar_is_spdi <- function(term) {
  grepl(
    "^[A-Za-z]+_[A-Za-z0-9]+\\.[0-9]+:[0-9]+:[A-Za-z0-9]*:[A-Za-z]*$",
    trimws(as.character(term))
  )
}

# The canonical SPDI of each variant in an esummary record. A record of one
# variant has one, and a haplotype has one per variant. ClinVar leaves it
# empty for a long deletion or duplication.
clinvar_record_spdis <- function(record) {
  variants <- biohttp::pluck_at(record, "variation_set")
  if (is.null(variants)) {
    return(character())
  }
  vapply(variants, function(variant) chr_at(variant, "canonical_spdi"), "")
}

# TRUE when a record is the record of one variant alone.
#
# A search for a variant also lists every haplotype and diplotype that holds
# it. For CFTR F508del the Canonical SPDI search lists the haplotype
# VCV000634837 before VCV000007105. Such a record has its own classification,
# so it is never taken for the variant.
#
# Counting the variants is not enough to tell them, because esummary lists a
# variant once for a diplotype that carries it twice: CYP2C19*23/*23 has one
# entry in `variation_set`. So the type of the record is read too. The record
# of a variant has the type of its variant, such as "Deletion" for both. A
# star allele made of one variant is typed "Haplotype, single variant", and
# it is accepted, because ClinVar often has no other record of that variant.
clinvar_is_single_variant <- function(record) {
  variants <- biohttp::pluck_at(record, "variation_set")
  if (length(variants) != 1L) {
    return(FALSE)
  }
  type <- chr_at(record, "obj_type")
  identical(type, chr_at(variants[[1]], "variant_type")) ||
    identical(type, "Haplotype, single variant")
}

# TRUE when a record is the record of one variant alone and that variant has
# the canonical SPDI. Case is ignored.
clinvar_has_spdi <- function(record, spdi) {
  clinvar_is_single_variant(record) &&
    identical(toupper(clinvar_record_spdis(record)), toupper(spdi))
}

# What to add to the detail when an SPDI of an insertion or a deletion matches
# no record, or "" for any other SPDI. The usual reason is the form: ClinVar's
# canonical SPDI spells out the whole repeat the change sits in, and the
# shortest form of the same change is another string.
clinvar_spdi_hint <- function(spdi) {
  alleles <- strsplit(paste0(spdi, ":"), ":", fixed = TRUE)[[1]][3:4]
  if (nchar(alleles[[1]]) == nchar(alleles[[2]])) {
    return("")
  }
  paste0(
    " ClinVar matches the canonical SPDI. For an insertion or a deletion in",
    " a repeat it spells out the whole repeat, as in",
    " NC_000007.14:117559590:TCTT:T for CFTR F508del."
  )
}

# TRUE when a variant of the record starts at the sequence and position of
# `spdi`.
clinvar_at_position <- function(record, spdi) {
  position <- toupper(sub("^([^:]+:[0-9]+:).*$", "\\1", spdi))
  any(startsWith(toupper(clinvar_record_spdis(record)), position), na.rm = TRUE)
}

# The accession and the change of an HGVS name, in lower case, or NULL when
# `x` is not a coding, genomic, non-coding or mitochondrial HGVS name.
# "NM_004333.6(BRAF):c.1799T>A (p.Val600Glu)" gives "nm_004333" and
# "c.1799t>a".
#
# The version is dropped, because a record keeps the version it was titled
# with: CFTR F508del is NM_000492.3 in its title, and the current transcript
# is NM_000492.4. Bases or a length written after del or dup are dropped too,
# so c.1521_1523delCTT reads as c.1521_1523del and c.1798_1799delGTinsAA as
# c.1798_1799delinsAA, the forms ClinVar titles use. The change ends at a
# space or at an opening round bracket, so a protein change written after it
# is left out with or without a space, as in c.524G>A(p.Arg175His).
clinvar_hgvs_name <- function(x) {
  parts <- regmatches(
    x,
    regexec(
      "^\\s*([^:().[:space:]]+)(?:\\.[0-9]+)?(?:\\([^)]*\\))?:([cgmn]\\.[^[:space:](]+)",
      x,
      perl = TRUE
    )
  )[[1]]
  if (length(parts) != 3) {
    return(NULL)
  }
  change <- sub("del[acgtn]+ins", "delins", tolower(parts[[3]]))
  # m. is the genomic numbering of the mitochondrial genome, so m.3243A>G
  # and g.3243A>G on NC_012920.1 are one change. ClinVar titles with m.
  change <- sub("^m\\.", "g.", change)
  c(
    accession = tolower(parts[[2]]),
    change = sub("(del|dup)([acgtn]+|[0-9]+)$", "\\1", change)
  )
}

# The accession of an HGVS name with its version, as in "NM_000546.6", or NA.
clinvar_hgvs_accession <- function(x) {
  found <- regmatches(x, regexec("^\\s*([^:()[:space:]]+)[(:]", x))[[1]]
  if (length(found) == 2) found[[2]] else NA_character_
}

# The HGVS name in `x` as a quoted phrase for esearch, or NULL when `x` is
# not an HGVS name. The phrase is the accession, a colon and the change, as
# they are written in `x`. The gene in brackets and a protein change are left
# out, because a phrase with them in it matches only where they are written
# the same way: "NM_000546.6:c.524G>A (p.Arg175His)" as a phrase lists
# nothing.
#
# With `short`, bases or a length written after del or dup are dropped, as
# clinvar_hgvs_name() does. ClinVar keeps NC_000013.11:g.32340301del as a
# name and no NC_000013.11:g.32340301delT.
clinvar_hgvs_phrase <- function(x, short = FALSE) {
  x <- gsub("\"", "", as.character(x), fixed = TRUE)
  parts <- regmatches(
    x,
    regexec(
      "^\\s*([^:()[:space:]]+)(?:\\([^)]*\\))?:([cgmn]\\.[^[:space:](]+)",
      x,
      perl = TRUE
    )
  )[[1]]
  if (length(parts) != 3) {
    return(NULL)
  }
  change <- parts[[3]]
  if (short) {
    change <- sub("del[ACGTN]+ins", "delins", change, ignore.case = TRUE)
    change <- sub(
      "(del|dup)([ACGTN]+|[0-9]+)$",
      "\\1",
      change,
      ignore.case = TRUE
    )
  }
  paste0("\"", parts[[2]], ":", change, "\"")
}

# TRUE when esearch read a quoted term as one phrase in `field`, going by the
# translation of the query in its reply.
#
# esearch breaks some quoted terms up. A name with nested square brackets,
# "NM_000492.4:c.[350G>A;1210-12[5]]", is cut at the inner bracket, and what
# is searched is the word "12" in all fields. It also reads a field tag it
# does not know as all fields, with no error. In both cases the list is not
# the list of the phrase, and the translation shows it.
clinvar_read_as_phrase <- function(translation, field) {
  if (length(translation) != 1L || is.na(translation)) {
    return(FALSE)
  }
  grepl(
    paste0("^\\(?\"[^\"]*\"\\[", field, "\\]\\)?$"),
    translation
  )
}

# TRUE when the title of a record is the HGVS name `name`, as read by
# clinvar_hgvs_name(). Only the title is read. A haplotype lists the name of
# each of its variants, and its title names them all, so it does not match.
clinvar_has_hgvs <- function(record, name) {
  identical(clinvar_hgvs_name(chr_at(record, "title")), name)
}

# TRUE when the title of a record can show that the record is another change
# than the HGVS name `name`: the title is on the accession of the name, and
# its change is not in repeat notation.
#
# ClinVar titles many changes in a short repeat by the repeat and its new
# count. MLH1 p.Lys618del is NM_000249.4(MLH1):c.1846AAG[2], and the same
# deletion is also written c.1852_1854del. The two strings name one change,
# so a title with a count in square brackets says nothing about a term in
# the other form.
clinvar_title_comparable <- function(record, name) {
  title <- clinvar_hgvs_name(chr_at(record, "title"))
  identical(unname(title["accession"]), unname(name["accession"])) &&
    !grepl("\\[[0-9]+\\]", title[["change"]])
}

#' Collapse a ClinVar trait set into one condition string
#'
#' Needs no network.
#'
#' @param germline The `germline_classification` block of an esummary record.
#'
#' @return A single semicolon-separated string, or `NA_character_`.
#'
#' @inherit clinvar_classification references
#'
#' @examples
#' clinvar_conditions(list(trait_set = list(list(trait_name = "RASopathy"))))
#'
#' @export
clinvar_conditions <- function(germline) {
  traits <- biohttp::pluck_at(germline, "trait_set")
  if (is.null(traits) || length(traits) == 0) {
    return(NA_character_)
  }
  names <- vapply(traits, function(trait) chr_at(trait, "trait_name"), "")
  names <- unique(names[!is.na(names) & nzchar(names)])
  if (length(names) == 0) NA_character_ else paste(names, collapse = "; ")
}

#' Turn a ClinVar esummary record into a table
#'
#' Needs no network. Takes one record from the `result` block of an esummary
#' response, not the whole response, because the record is keyed by UID and the
#' caller already knows which UID it asked for.
#'
#' @section Somatic classifications:
#' A record can carry up to three classifications. `significance` is the
#' germline one. `clinical_impact` is the somatic clinical impact, such as
#' `"Tier I - Strong"`, and `oncogenicity` is the somatic oncogenicity, such
#' as `"Oncogenic"`. ClinVar sends an empty description for a classification a
#' record does not have, and each column is `NA` then, not `""`. So a
#' somatic-only record has `significance` `NA`, and its `review_status` and
#' `last_evaluated` are `NA` too.
#'
#' Each classification has its own review status. `review_status` is the one
#' of the germline classification, `clinical_impact_review_status` the one of
#' the clinical impact, and `oncogenicity_review_status` the one of the
#' oncogenicity. Each is `NA` when the record has no such classification.
#'
#' @param record A parsed ClinVar esummary record.
#' @param uid The ClinVar UID the record came from.
#'
#' @return A one-row tibble with `uid`, `accession`, `title`, `significance`,
#'   `review_status`, `last_evaluated`, `conditions`, `clinical_impact`,
#'   `oncogenicity`, `clinical_impact_review_status`, and
#'   `oncogenicity_review_status`. `last_evaluated` is the date of the germline
#'   classification, and `NA` when the record has none or ClinVar holds no
#'   date for it. `NULL` when `record` is absent.
#'
#' @inherit clinvar_classification references
#'
#' @examples
#' record <- list(
#'   accession = "VCV000040389",
#'   title = "NM_004333.6(BRAF):c.1799T>G (p.Val600Gly)",
#'   germline_classification = list(
#'     description = "Pathogenic",
#'     review_status = "reviewed by expert panel"
#'   )
#' )
#' clinvar_parse_record(record, "40389")
#'
#' @export
clinvar_parse_record <- function(record, uid = NA_character_) {
  if (is.null(record)) {
    return(NULL)
  }
  germline <- biohttp::pluck_at(record, "germline_classification")
  # The blocks have other names than the columns, since tibble() reads a name
  # used in a later column as the column made before it.
  impact_block <- biohttp::pluck_at(record, "clinical_impact_classification")
  onco_block <- biohttp::pluck_at(record, "oncogenicity_classification")
  tibble::tibble(
    uid = as.character(uid),
    accession = chr_at(record, "accession"),
    title = chr_at(record, "title"),
    significance = clinvar_description(germline),
    review_status = clinvar_text(germline, "review_status"),
    last_evaluated = clinvar_last_evaluated(germline),
    conditions = clinvar_conditions(germline),
    clinical_impact = clinvar_description(impact_block),
    oncogenicity = clinvar_description(onco_block),
    clinical_impact_review_status = clinvar_text(impact_block, "review_status"),
    oncogenicity_review_status = clinvar_text(onco_block, "review_status")
  )
}

# The two review status columns of the somatic classifications. They are the
# last columns of every table that has them.
CLINVAR_SOMATIC_REVIEW <- c(
  "clinical_impact_review_status",
  "oncogenicity_review_status"
)

# One text field of a classification block. ClinVar does not leave out a
# classification a record lacks. It sends the block with every text field
# empty, so "" becomes NA here. Otherwise it reads as a value.
clinvar_text <- function(block, field) {
  value <- chr_at(block, field)
  if (length(value) != 1L || is.na(value) || !nzchar(trimws(value))) {
    return(NA_character_)
  }
  value
}

# The description of one classification block, NA when the record has no
# such classification.
clinvar_description <- function(block) {
  clinvar_text(block, "description")
}

# The evaluation date of one classification block. ClinVar sends
# "1/01/01 00:00" for a classification the record does not have, and for one
# with no evaluation date. That is no date, so it becomes NA.
clinvar_last_evaluated <- function(block) {
  value <- chr_at(block, "last_evaluated")
  if (
    length(value) != 1L ||
      is.na(value) ||
      !nzchar(trimws(value)) ||
      grepl("^0*1/0?1/0?1( |$)", value)
  ) {
    return(NA_character_)
  }
  value
}

#' Bucket a ClinVar significance string into a coarse category
#'
#' Needs no network. For colouring and grouping, where the full free-text
#' significance is too granular to plot.
#'
#' The order of the checks matters. A conflicting record usually contains the
#' word "pathogenic" too, so conflicting has to win over pathogenic or every
#' conflicting record reads as pathogenic.
#'
#' Vectorised: one category per value. A missing significance is `NA`, not
#' `"Other"`. That is the case for a somatic-only record, which has no
#' germline classification, so it is not grouped with drug response or risk
#' factor.
#'
#' @param significance ClinVar clinical significance strings.
#'
#' @return A character vector the length of `significance`, each element one
#'   of `"Conflicting"`, `"Pathogenic / likely"`, `"Benign / likely"`,
#'   `"Uncertain"`, `"Other"`, or `NA`. `NULL` gives `"Other"`.
#'
#' @inherit clinvar_classification references
#'
#' @examples
#' clinvar_category("Pathogenic")
#' clinvar_category("Conflicting interpretations of pathogenicity")
#' clinvar_category(c("Likely benign", NA, "drug response"))
#'
#' @export
clinvar_category <- function(significance) {
  if (is.null(significance)) {
    return("Other")
  }
  value <- tolower(as.character(significance))
  out <- rep("Other", length(value))
  # Assigned from the weakest test to the strongest, so the last match wins
  # and conflicting beats pathogenic.
  out[grepl("uncertain", value)] <- "Uncertain"
  out[grepl("benign", value)] <- "Benign / likely"
  out[grepl("pathogenic", value)] <- "Pathogenic / likely"
  out[grepl("conflict", value)] <- "Conflicting"
  out[is.na(value) | !nzchar(trimws(value))] <- NA_character_
  out
}

#' Look up the ClinVar classification for a variant
#'
#' Searches ClinVar for `term` and returns the classification of one record.
#'
#' @section A term can match several records:
#' ClinVar's search is a text search, and an rsID or an HGVS name often matches
#' more than one record. `rs113488022` matches BRAF V600G and V600E, and ClinVar
#' lists V600G first. `NM_004333.6:c.1799T>A`, the HGVS name of V600E, read as
#' plain words lists BRAF L597Q and I208V first, two other variants.
#'
#' There are three ways to get the record you mean:
#'
#' * Pass a VCV accession such as `VCV000013961`. It matches one record.
#' * Pass an SPDI or an HGVS name. The next two sections say how each is
#'   matched.
#' * Pass `allele`, the protein change you mean, such as `"V600E"` or
#'   `"p.Val600Glu"`. It is checked against each record's own list of protein
#'   changes, and the first record that has it is returned.
#'
#' Otherwise the first record ClinVar lists is returned, and `n_matches` says
#' how many records the term matched. A value above 1 means the row may be
#' for a different variant from the one you meant.
#'
#' Only the first 20 records ClinVar lists are fetched, so `allele` is checked
#' against those. An rsID or an HGVS name matches far fewer. An SPDI term,
#' and the Variant name search of an HGVS name, read up to 500.
#'
#' @section SPDI terms:
#' An SPDI such as `NC_000007.14:140753335:A:T` is searched in ClinVar's
#' Canonical SPDI field, and the record returned is the record of that
#' variant alone: its own canonical SPDI equals the term, compared without
#' case. The plain text search is not used, because it reads an SPDI as loose
#' words: `NC_000012.12:25245349:C:T`, KRAS G12D, lists G12A first.
#'
#' The field also lists every haplotype and diplotype that holds the variant.
#' Those are other records with their own classifications, and they are
#' skipped. CYP2C19*2, `NC_000010.11:94781858:G:A`, is listed after 35
#' star-allele records, so every record listed is read, up to 500, 200 to a
#' request. Where ClinVar has no record of the variant alone and has a star
#' allele made of that one variant, typed `Haplotype, single variant`, that
#' record is returned.
#'
#' When no record has the SPDI the result is `no_data`, and `detail` gives
#' the number of other records at that position, from a second search. If
#' that search fails, the count is left out. When more than 500 records hold
#' the SPDI and the record was not among the 500 read, the result is
#' `no_data` too, and `detail` says the list was cut.
#'
#' The term has to be the canonical SPDI, the form ClinVar shows on the
#' record page. For an insertion or a deletion in a repeat that form spells
#' out the whole repeat, as in `NC_000007.14:117559590:TCTT:T` for CFTR
#' F508del. The shortest form of the same deletion matches no record, and
#' `detail` says so for an SPDI whose two alleles differ in length.
#'
#' With `allele`, the records that have the SPDI are found first, and
#' `allele` is then checked on them.
#'
#' @section HGVS terms:
#' An HGVS name is a term that holds `:c.`, `:g.`, `:n.` or `:m.`. The name
#' searched is the accession and the change. A gene in brackets or a protein
#' change in the term is left out. Up to three kinds of search are made, and
#' the first that settles the answer ends the lookup.
#'
#' 1. The name in ClinVar's Variant name field. It holds the names ClinVar
#'    keeps for a record: the current HGVS names on every transcript and
#'    sequence, and synonyms. The whole list is read, up to 500 records.
#'    When it holds one record of a variant alone, that record is returned,
#'    whatever its title, and `n_matches` is 1. ClinVar keeps
#'    `NM_000492.4:c.1520_1522delTCT` as a name of CFTR F508del, and the
#'    record is titled `c.1521_1523del`. The haplotypes and diplotypes that
#'    hold the variant are listed with it and are not counted:
#'    `NM_000769.4:c.681G>A`, CYP2C19*2, lists 35 of them before the
#'    variant's own record. A list with several such records or none is read
#'    by its titles, as described below. A name with bases written after
#'    `del` or `dup`, such as `NC_000013.11:g.32340301delT`, is searched in
#'    this field a second time with the bases dropped, the form ClinVar
#'    keeps.
#' 2. The name as a quoted phrase in all fields. The Variant name field has
#'    no name on an older transcript version, and the phrase finds those:
#'    `NM_000546.5:c.215C>G` lists the record ClinVar titles
#'    `NM_000546.6(TP53):c.215C>G`. All fields include the free text of
#'    submissions, so the phrase also lists a record whose text mentions the
#'    name of another variant. `NM_000053.4:c.51+1G>T` lists a record of
#'    `c.2953del` that way, and ClinVar has no record of `c.51+1G>T`. So a
#'    record is taken from this list only when its title has the same change
#'    on the same accession, with the version ignored. esearch breaks up some
#'    quoted names, such as a haplotype name with nested square brackets, and
#'    searches a part of them. Its reply shows that, and such a list is not
#'    used.
#' 3. The term as plain words, read by its titles. This search lists any
#'    record that holds the two halves of the name somewhere, 138 records for
#'    `NM_000152.5:c.-32-13T>G`.
#'
#' With `allele`, a list from the Variant name field or from the plain
#' search is first cut down to the records with the protein change. In the
#' phrase list the titles are read first, and `allele` is then checked on
#' the records titled with the name.
#'
#' When the phrase lists records, none of them is titled with the name, and
#' the plain search lists nothing, the result is `no_data`. `detail` names
#' the records the name was found in, when the whole phrase list was read.
#' That is the result for a name on an older version of a transcript ClinVar
#' does not title the record with, such as `NM_033360.2:c.35G>A`.
#'
#' The titles of a list from the Variant name field or from the plain search
#' are read this way:
#'
#' * When one record is titled with the same change on the same transcript
#'   or sequence, that record is returned and `n_matches` is 1. The version
#'   of the accession is ignored, so `NM_000492.4:c.1521_1523del` finds the
#'   record ClinVar titles `NM_000492.3(CFTR):c.1521_1523del`.
#' * When every record is titled on that accession and none has the change,
#'   the result is `no_data`. `NM_001048174.2:c.452C>G` lists two records,
#'   titled `c.536C>G` and `c.410C>G` on that transcript. `detail` names the
#'   records listed and, when it is another version than the one in the
#'   term, the version ClinVar titles them with, which is the version to try.
#' * When a title is on another accession, the change cannot be compared,
#'   so the first record listed is returned as for any other term, and
#'   `n_matches` is the number the search matched. That is the case for a
#'   name on a transcript other than the one ClinVar titles the record with.
#'   It is also the case for a title in repeat notation: ClinVar titles MLH1
#'   p.Lys618del `NM_000249.4(MLH1):c.1846AAG[2]`, and
#'   `NM_000249.4:c.1852_1854del` names the same deletion. The same holds
#'   when more than one record is titled with the change, and when the search
#'   matched more records than were read.
#'
#' @section The NCBI API key:
#' Set `NCBI_API_KEY` and every request carries it, which raises the rate limit
#' from 3 to 10 requests a second. It is passed as a `secret_query`, so it stays
#' out of the cache key and out of every message. Without one the client works
#' at the lower limit, and the default `throttle` follows: 3 a second without
#' a key, 10 with one.
#'
#' @section Identifying the caller:
#' NCBI asks every client to send `tool` and `email`. They are read from
#' `BIOHTTP_CALLER_IDENTITY` and `BIOHTTP_CONTACT_EMAIL`, the same variables
#' biohttp builds its User-Agent from, and a blank one is omitted. They are
#' ordinary query parameters, so they are part of the cache key.
#'
#' @param term One search term: an rsID, a VCV accession, a canonical SPDI or
#'   an HGVS name. A VCV accession or an SPDI names one record. An rsID or an
#'   HGVS name can match several. More than one value is an error.
#' @param throttle A throttle spec, see [biohttp::req_defaults()]. Defaults to
#'   the documented E-utilities rate for the key in use.
#' @param allele Optional. The protein change you mean, such as `"V600E"` or
#'   `"p.Val600Glu"`, for a `term` that can match several records. A
#'   frameshift can be given in the full HGVS form, such as
#'   `"p.Gln1756ProfsTer74"`, and is matched as ClinVar's `"Q1756fs"`. An
#'   in-frame deletion or duplication, such as `"p.Phe508del"`, is matched
#'   against the protein change in the record's title, because ClinVar leaves
#'   its `protein_change` field empty. `NULL`, `NA` and `""` mean no filter.
#' @param ... Passed to [biohttp::get_json()].
#'
#' @return A biohttp envelope whose `data` is a one-row tibble with the columns
#'   of [clinvar_parse_record()] and `n_matches`, the number of records that fit
#'   the request. `n_matches` comes after `oncogenicity`, and the two review
#'   status columns of the somatic classifications are last. `no_data` when
#'   nothing matches, including when no record has the protein change in
#'   `allele`, the SPDI in `term`, or the change of an HGVS `term` on its own
#'   transcript.
#'
#' @references
#' Landrum et al. (2018). ClinVar: improving access to variant
#' interpretations and supporting evidence. Nucleic Acids Research 46(D1),
#' D1062-D1067. \doi{10.1093/nar/gkx1153}
#'
#' Service documentation: <https://www.ncbi.nlm.nih.gov/clinvar/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(clinvar_classification("NC_000007.14:140753335:A:T"))
#' biohttp::body_or_null(clinvar_classification("rs113488022", allele = "V600E"))
#' }
#'
#' @export
clinvar_classification <- function(
  term,
  throttle = clinvar_throttle(),
  allele = NULL,
  ...
) {
  check_one_value(term, substitute(term), "term", "Call this once per variant.")
  if (biohttp::is_blank(term)) {
    return(biohttp::status_no_data(
      source = "ClinVar",
      detail = "no variant identifier was supplied"
    ))
  }
  if (length(allele) > 1) {
    stop("allele has to be a single protein change", call. = FALSE)
  }
  wanted <- if (biohttp::is_blank(allele)) {
    NULL
  } else {
    clinvar_protein_change(allele)
  }
  picked <- if (clinvar_is_spdi(term)) {
    clinvar_pick(clinvar_spdi_records(term, throttle, ...), term, wanted)
  } else if (is.null(clinvar_hgvs_phrase(term))) {
    clinvar_pick(
      clinvar_fetch(as.character(term), term, throttle, ...),
      term,
      wanted
    )
  } else {
    clinvar_hgvs_records(term, wanted, throttle, ...)
  }
  if (!is.null(picked$stop)) {
    return(picked$stop)
  }
  records <- picked$records
  matched <- picked$matched

  parsed <- clinvar_parse_record(records[[1]], names(records)[[1]])
  parsed$n_matches <- as.integer(matched)
  # n_matches keeps its place, and the somatic review statuses come after it.
  parsed <- parsed[c(
    setdiff(names(parsed), CLINVAR_SOMATIC_REVIEW),
    CLINVAR_SOMATIC_REVIEW
  )]
  biohttp::status_ok(data = parsed, source = "ClinVar", http = picked$http)
}

# The record to return from a list clinvar_fetch() read, in the same shape:
# `records` with the one to return first, `matched` and `http`, or `stop`.
# `wanted` is the protein change from `allele`, or NULL, and it cuts the list
# down first. `rule` says how the list was made, which decides what its
# records can be trusted for:
#
# * "first": no rule. The first record listed is returned.
# * "name": the Variant name field of an HGVS name. A record in the list is
#   one ClinVar keeps that exact name for, which says more than its title:
#   ClinVar keeps NM_000492.4:c.1520_1522delTCT for CFTR F508del and titles
#   the record c.1521_1523del. So when the list holds the record of one
#   variant alone, and only one, that record is returned with no look at its
#   title. The haplotypes and diplotypes that hold the variant are listed
#   with it and do not count. Any other list is read as a "plain" one.
# * "plain": the words of an HGVS name in all fields. One record titled with
#   the name is the record. When no record is, and every title is on the
#   accession of the name, the titles show that the records are other
#   changes, and the result is no_data. A title on another accession or in
#   repeat notation cannot be compared, and neither can a list that was cut,
#   so the first record listed is returned then, and `matched` shows how many
#   there were.
# * "phrase": an HGVS name as a phrase in all fields. All fields include the
#   free text of submissions, and a comment on one record can name another
#   variant. So a record is returned only when its title has the name. With
#   no such record the result holds `unresolved`, TRUE, and nothing to
#   return. The titles are read first here, and `wanted` cuts down the
#   records that are titled with the name.
clinvar_pick <- function(found, term, wanted, rule = "first") {
  if (!is.null(found$stop)) {
    return(found)
  }
  records <- found$records
  matched <- found$matched
  if (rule == "phrase") {
    # The titles are read before the protein change. A record titled with
    # the name is the record of the name, and one that lacks the protein
    # change asked for is reported as that below, not as a mention.
    name <- clinvar_hgvs_name(as.character(term))
    titled <- vapply(records, clinvar_has_hgvs, logical(1), name = name)
    if (!any(titled)) {
      return(list(unresolved = TRUE))
    }
    records <- records[titled]
    matched <- length(records)
  }
  if (!is.null(wanted)) {
    has_it <- vapply(
      records,
      clinvar_has_protein_change,
      logical(1),
      change = wanted
    )
    if (!any(has_it)) {
      return(list(
        stop = biohttp::status_no_data(
          source = "ClinVar",
          http = found$http,
          detail = paste0(
            "no ClinVar record for ",
            term,
            " has the protein change ",
            wanted
          )
        )
      ))
    }
    records <- records[has_it]
    matched <- length(records)
  }
  picked <- function(records, matched) {
    list(records = records, matched = matched, http = found$http)
  }
  if (rule %in% c("first", "phrase")) {
    return(picked(records, matched))
  }
  if (rule == "name" && isTRUE(found$complete)) {
    alone <- vapply(records, clinvar_is_single_variant, logical(1))
    if (sum(alone) == 1L) {
      return(picked(records[alone], 1L))
    }
  }
  name <- clinvar_hgvs_name(as.character(term))
  same <- vapply(records, clinvar_has_hgvs, logical(1), name = name)
  if (sum(same) == 1L) {
    return(picked(records[same], 1L))
  }
  comparable <- vapply(
    records,
    clinvar_title_comparable,
    logical(1),
    name = name
  )
  if (!any(same) && all(comparable) && isTRUE(found$complete)) {
    return(list(
      stop = biohttp::status_no_data(
        source = "ClinVar",
        http = found$http,
        detail = clinvar_other_change_detail(term, records)
      )
    ))
  }
  picked(records, matched)
}

# The record of an HGVS name, in the shape clinvar_pick() returns. Up to three
# searches are made, and the first that settles the answer ends the lookup:
#
# 1. The name in the Variant name field, "<name>"[VRNM], which holds the
#    names ClinVar keeps for a record: the current HGVS names on every
#    transcript, and synonyms such as NM_000492.4:c.1520_1522delTCT for CFTR
#    F508del. It holds no name on an older transcript version. A name with
#    bases written after del or dup is looked for in both forms, with them
#    and without.
# 2. The name as a phrase in all fields. That finds a name on an older
#    version, such as NM_000546.5:c.215C>G. It also finds a record whose
#    free text mentions the name: the phrase NM_000053.4:c.51+1G>T lists
#    VCV000995999, a record of c.2953del with a comment on the other variant.
#    So only a record titled with the name is taken from this list.
# 3. The term as plain words, read by its titles. For
#    NM_000152.5:c.-32-13T>G this search lists 138 records, any record that
#    holds the two halves of the name somewhere, which is why it comes last.
#
# A failed search is returned as it is, and no later search is made.
clinvar_hgvs_records <- function(term, wanted, throttle, ...) {
  phrase <- clinvar_hgvs_phrase(term)
  # The name with the bases after del or dup dropped is a second form to look
  # for in the Variant name field, when the name is written with them.
  names <- unique(c(phrase, clinvar_hgvs_phrase(term, short = TRUE)))
  for (name in names) {
    # The whole list is read, because the haplotypes and diplotypes that hold
    # a variant are listed before its own record: 35 of them for
    # NM_000769.4:c.681G>A, CYP2C19*2.
    by_name <- clinvar_fetch(
      paste0(name, "[VRNM]"),
      term,
      throttle,
      retmax = CLINVAR_SPDI_MAX_RECORDS,
      phrase_in = "VRNM",
      ...
    )
    if (!isTRUE(by_name$empty)) {
      return(clinvar_pick(by_name, term, wanted, rule = "name"))
    }
  }

  by_phrase <- clinvar_fetch(
    phrase,
    term,
    throttle,
    phrase_in = "All Fields",
    ...
  )
  if (!is.null(by_phrase$stop) && !isTRUE(by_phrase$empty)) {
    return(by_phrase)
  }
  if (is.null(by_phrase$stop)) {
    picked <- clinvar_pick(by_phrase, term, wanted, rule = "phrase")
    if (!isTRUE(picked$unresolved)) {
      return(picked)
    }
  }

  plain <- clinvar_fetch(as.character(term), term, throttle, ...)
  # Nothing has the name, and the phrase is in the text of some records. The
  # detail names them, so the caller can see what the name was found beside.
  # That holds only for a phrase list read in full. In a list that was cut,
  # the record of the name can be in the part not read.
  if (
    isTRUE(plain$empty) &&
      is.null(by_phrase$stop) &&
      isTRUE(by_phrase$complete)
  ) {
    return(list(
      stop = biohttp::status_no_data(
        source = "ClinVar",
        http = by_phrase$http,
        detail = clinvar_mention_detail(term, by_phrase$records)
      )
    ))
  }
  clinvar_pick(plain, term, wanted, rule = "plain")
}

# The detail for an HGVS name no record has, when the phrase is in the text
# of some records. It names up to three of them.
clinvar_mention_detail <- function(term, records) {
  titles <- vapply(records, function(record) chr_at(record, "title"), "")
  shown <- utils::head(titles, 3)
  paste0(
    "ClinVar keeps no record under the name ",
    term,
    ". The name appears in the text of: ",
    paste(shown, collapse = "; "),
    if (length(titles) > length(shown)) {
      paste0(" and ", length(titles) - length(shown), " more")
    },
    "."
  )
}

# The detail for an HGVS term whose listed records are all titled on its
# accession with another change. It names the records, and the version ClinVar
# titles them with when that is not the version in the term.
clinvar_other_change_detail <- function(term, records) {
  titles <- vapply(records, function(record) chr_at(record, "title"), "")
  shown <- utils::head(titles, 3)
  titled_on <- clinvar_hgvs_accession(titles[[1]])
  paste0(
    "no ClinVar record listed for ",
    term,
    " is titled with that change. Listed: ",
    paste(shown, collapse = "; "),
    if (length(titles) > length(shown)) {
      paste0(" and ", length(titles) - length(shown), " more")
    },
    ".",
    if (!identical(titled_on, clinvar_hgvs_accession(as.character(term)))) {
      paste0(
        " ClinVar titles the record on ",
        titled_on,
        ", so try the term with that version."
      )
    }
  )
}

# One esearch for `query` and one esummary for each 200 of the UIDs it lists.
#
# The result is a list. On success it holds `records`, named by UID,
# `matched`, the number of records the search matched, `complete`, TRUE when
# the search listed all of them, and `http`. Otherwise it holds `stop`, an
# envelope for the caller to return: the failing envelope of a request, or
# no_data when the search or the summary is empty. `empty` is TRUE in the
# no_data case. `term` is the caller's own term, for the detail, and `retmax`
# is the number of UIDs the search is asked for.
#
# `phrase_in` is for a query that is one quoted phrase: the field it is meant
# to be searched in, "VRNM" or "All Fields". When esearch did not read it as
# one phrase in that field, its list is some other search's list. It is then
# treated as empty, and no summary is asked for.
clinvar_fetch <- function(
  query,
  term,
  throttle,
  retmax = CLINVAR_MAX_RECORDS,
  phrase_in = NULL,
  ...
) {
  identity <- clinvar_identity_query()
  search <- biohttp::get_json(
    EUTILS_BASE,
    path = "esearch.fcgi",
    query = c(
      list(
        db = "clinvar",
        term = query,
        retmode = "json",
        retmax = retmax
      ),
      identity
    ),
    source = "ClinVar",
    throttle = throttle,
    secret_query = clinvar_secret_query(),
    ...
  )
  if (!isTRUE(search$ok)) {
    return(list(stop = search))
  }
  # esearch reports some failures with HTTP 200 and the message under ERROR,
  # in place of the list. That is a failed search, not an empty list.
  failure <- biohttp::pluck_at(search$data, "esearchresult", "ERROR")
  if (!is.null(failure)) {
    return(list(
      stop = biohttp::status_error(
        source = "ClinVar",
        http = search$http,
        detail = paste0(
          "ClinVar search failed: ",
          paste(as.character(unlist(failure)), collapse = "; ")
        )
      )
    ))
  }
  ids <- biohttp::pluck_at(search$data, "esearchresult", "idlist")
  translation <- chr_at(
    biohttp::pluck_at(search$data, "esearchresult"),
    "querytranslation"
  )
  if (!is.null(phrase_in) && !clinvar_read_as_phrase(translation, phrase_in)) {
    ids <- NULL
  }
  if (is.null(ids) || length(ids) == 0) {
    return(list(
      stop = biohttp::status_no_data(
        source = "ClinVar",
        http = search$http,
        detail = paste0("no ClinVar record for ", term)
      ),
      empty = TRUE
    ))
  }
  ids <- as.character(unlist(ids, use.names = FALSE))
  matched <- suppressWarnings(as.integer(
    biohttp::pluck_at(search$data, "esearchresult", "count", default = NA)
  ))
  if (is.na(matched)) {
    matched <- length(ids)
  }

  result <- list()
  chunks <- split(ids, ceiling(seq_along(ids) / CLINVAR_SUMMARY_CHUNK))
  for (chunk in chunks) {
    summary <- biohttp::get_json(
      EUTILS_BASE,
      path = "esummary.fcgi",
      query = c(
        list(
          db = "clinvar",
          id = paste(chunk, collapse = ","),
          retmode = "json"
        ),
        identity
      ),
      source = "ClinVar",
      throttle = throttle,
      secret_query = clinvar_secret_query(),
      ...
    )
    # A lost chunk can hold the record asked for, so it fails the lookup.
    if (!isTRUE(summary$ok)) {
      return(list(stop = summary))
    }
    # esummary reports a UID list it cannot read with HTTP 200: an `error`
    # beside the records it did read, or an `esummaryresult` message with no
    # `result` at all. Both are a failed request, not an empty summary.
    failure <- biohttp::pluck_at(summary$data, "error") %||%
      if (is.null(biohttp::pluck_at(summary$data, "result"))) {
        biohttp::pluck_at(summary$data, "esummaryresult") %||%
          "the reply holds no result"
      }
    if (!is.null(failure)) {
      return(list(
        stop = biohttp::status_error(
          source = "ClinVar",
          http = summary$http,
          detail = paste0(
            "ClinVar summary failed: ",
            paste(as.character(unlist(failure)), collapse = "; ")
          )
        )
      ))
    }
    result <- c(result, biohttp::pluck_at(summary$data, "result"))
  }
  records <- lapply(ids, function(uid) result[[uid]])
  names(records) <- ids
  # esummary answers a UID it cannot summarise with a record that holds only
  # `error` and `uid`. Parsing that gives a row of NA, so it is dropped here and
  # a real record later in the list is used instead.
  records <- Filter(
    function(record) !is.null(record) && is.null(record$error),
    records
  )
  if (length(records) == 0) {
    return(list(
      stop = biohttp::status_no_data(
        source = "ClinVar",
        http = summary$http,
        detail = paste0(
          "ClinVar returned no summary for UID ",
          paste(ids, collapse = ", ")
        )
      ),
      empty = TRUE
    ))
  }
  list(
    records = records,
    matched = matched,
    complete = matched <= length(ids),
    http = summary$http
  )
}

# The records of the one variant an SPDI names, in the shape clinvar_fetch()
# returns.
#
# The first search is the Canonical SPDI field, which matches the whole SPDI
# and has to be given the term in quotes. Every record it lists is read, up
# to CLINVAR_SPDI_MAX_RECORDS, because the record of the variant alone can be
# the last one. When the list is longer than that and the record was not in
# the part read, the detail says the list was cut. ClinVar may hold the
# record all the same.
#
# When the whole list holds no such record, the second search is the sequence
# and the position as plain words. It lists the records at the position, so
# they can be counted for the detail, and each of them is checked for the SPDI
# as well. It only adds a count to an answer the first search has given, so
# when it fails the answer goes out with no count.
clinvar_spdi_records <- function(term, throttle, ...) {
  spdi <- trimws(as.character(term))
  exact <- function(records) {
    own <- Filter(function(record) clinvar_has_spdi(record, spdi), records)
    # The record typed as its variant comes before a one-variant haplotype.
    is_haplotype <- vapply(
      own,
      function(record) {
        identical(chr_at(record, "obj_type"), "Haplotype, single variant")
      },
      logical(1)
    )
    c(own[!is_haplotype], own[is_haplotype])
  }
  found <- clinvar_fetch(
    paste0("\"", spdi, "\"[CSPDI]"),
    term,
    throttle,
    retmax = CLINVAR_SPDI_MAX_RECORDS,
    ...
  )
  if (!is.null(found$stop) && !isTRUE(found$empty)) {
    return(found)
  }
  http <- found$http %||% found$stop$http
  own <- exact(found$records %||% list())
  if (length(own) > 0) {
    return(list(records = own, matched = length(own), http = http))
  }
  if (identical(found$complete, FALSE)) {
    return(list(
      stop = biohttp::status_no_data(
        source = "ClinVar",
        http = http,
        detail = paste0(
          "ClinVar lists ",
          found$matched,
          " records that hold the SPDI ",
          spdi,
          ", and the first ",
          length(found$records),
          " were read. None of those is the record of that variant alone."
        )
      ),
      empty = TRUE
    ))
  }

  detail <- paste0("ClinVar has no record with the SPDI ", spdi, ".")
  at <- clinvar_fetch(
    sub("^([^:]+:[0-9]+):.*$", "\\1", spdi),
    term,
    throttle,
    retmax = CLINVAR_SPDI_MAX_RECORDS,
    ...
  )
  if (is.null(at$stop) || isTRUE(at$empty)) {
    records <- at$records %||% list()
    own <- exact(records)
    if (length(own) > 0) {
      return(list(records = own, matched = length(own), http = at$http))
    }
    detail <- paste0(
      detail,
      " Other records at that position",
      if (identical(at$complete, FALSE)) {
        paste0(", among the first ", length(records), " listed")
      },
      ": ",
      sum(vapply(records, clinvar_at_position, logical(1), spdi = spdi)),
      "."
    )
  }
  list(
    stop = biohttp::status_no_data(
      source = "ClinVar",
      http = http,
      detail = paste0(detail, clinvar_spdi_hint(spdi))
    ),
    empty = TRUE
  )
}
