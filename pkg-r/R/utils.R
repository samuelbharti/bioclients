# Internal helpers.
#
# `pluck_at()` and `is_blank()` come from biohttp and are not redefined here,
# so they cannot drift away from the transport layer.

`%||%` <- function(x, y) if (is.null(x)) y else x # nolint: object_name_linter.

# Stop when a single-value argument holds several values.
#
# Without this check, a vector of two genes passed to a single-value client
# fails inside an `if ()` with "the condition has length > 1", which does not
# say what went wrong. This stops first, before any request, and names the
# mistake. It is an argument error, not a service failure, so it raises
# instead of returning an envelope. NULL and a zero-length value pass: callers
# treat them as blank.
#
# `arg` is the expression the caller passed, from substitute(). It is the
# caller's own argument name in every client, and `default` covers the rest.
check_one_value <- function(x, arg, default, hint) {
  if (length(x) > 1L) {
    arg <- if (is.name(arg)) as.character(arg) else default
    stop(
      "`",
      arg,
      "` expects one value, not ",
      length(x),
      ". ",
      hint,
      call. = FALSE
    )
  }
  invisible(x)
}

# Strip anything that is not a plausible gene-identifier character.
#
# It lives here, not in mygene.R, because many clients take gene symbols.
clean_symbol <- function(symbol) {
  check_one_value(
    symbol,
    substitute(symbol),
    "symbol",
    "For many genes use the batch function, or call this once per gene."
  )
  if (biohttp::is_blank(symbol)) {
    return(NULL)
  }
  cleaned <- gsub("[^A-Za-z0-9._-]", "", trimws(as.character(symbol)))
  if (cleaned == "") NULL else cleaned
}

# Bring a UniProt accession into the form an endpoint will accept, or NULL.
#
# Separate from clean_symbol() because accessions are upper-case alphanumeric,
# so the looser gene-symbol rule would let through characters that end up in a
# URL path.
#
# An isoform suffix is kept and a version is dropped. An isoform is written
# P04637-2, and it is a different sequence, so the suffix is kept. VEP writes
# an accession with its entry version, P15056.255, and no endpoint here takes
# the version, so it is dropped. Deleting every hyphen and dot would glue the
# parts together into P046372 and P15056255, which UniProt answers with a 400.
#
# Anything else outside A-Z and 0-9 makes the value unusable, and NULL comes
# back. Deleting the character and joining what was on either side would build
# an accession nobody asked for.
clean_accession <- function(accession) {
  check_one_value(
    accession,
    substitute(accession),
    "accession",
    "Call this once per accession."
  )
  if (biohttp::is_blank(accession)) {
    return(NULL)
  }
  cleaned <- toupper(trimws(as.character(accession)))
  cleaned <- sub("\\.[0-9]+$", "", cleaned)
  if (!grepl("^[A-Z0-9]+(-[0-9]+)?$", cleaned)) {
    return(NULL)
  }
  cleaned
}

# Drop the version from an Ensembl gene id: ENSG00000141510.17 becomes
# ENSG00000141510. Ensembl and VEP write the versioned form, but MyGene and
# Open Targets index the bare id and find nothing for the other. Only an ENSG
# id is changed. A symbol or any other id keeps its dot. Vectorised, and NA
# stays NA.
strip_gene_version <- function(id) {
  sub("^(ENSG[0-9]+)\\.[0-9]+$", "\\1", id, ignore.case = TRUE)
}

# A numeric field from a parsed JSON list. NA by default when absent, but
# counts that are being summed want 0 instead, so the default is settable.
num_at <- function(x, key, default = NA) {
  as.numeric(biohttp::pluck_at(x, key, default = default))
}

# A character field from a parsed JSON list, NA when absent.
chr_at <- function(x, key) {
  as.character(biohttp::pluck_at(x, key, default = NA_character_))
}

# Pull one column out of a list of parsed JSON records.
#
# Nearly every parser in this package turns an array of records into a tibble
# column, following a key path that may be missing on any given record. Writing
# that as a bare vapply at each call site is where the length-zero and
# wrong-type bugs come from, so it lives here once.
#
# `...` is the key path, outermost first, the same as biohttp::pluck_at().
col_chr <- function(records, ...) {
  keys <- c(...)
  vapply(
    records,
    function(rec) {
      value <- do.call(
        biohttp::pluck_at,
        c(list(rec), as.list(keys), list(default = NA_character_))
      )
      if (length(value) == 0) NA_character_ else as.character(value)[[1]]
    },
    character(1)
  )
}

col_num <- function(records, ...) {
  keys <- c(...)
  vapply(
    records,
    function(rec) {
      value <- do.call(
        biohttp::pluck_at,
        c(list(rec), as.list(keys), list(default = NA_real_))
      )
      if (length(value) == 0) NA_real_ else as.numeric(value)[[1]]
    },
    numeric(1)
  )
}

# The envelope for a page after the first that failed.
#
# A client that reads a result in pages returns this in place of a short
# table. biohttp calls a 404 or an empty answer no_data, which on a later
# page does not mean "nothing found", because the first page had rows, so
# no_data becomes an error. Any other failure keeps its status, so a timeout
# still reads as one. `what` names the page and what it holds, and the detail
# is `what`, " failed: " and the detail of the response, or its status when
# it has none.
later_page_failure <- function(res, source, what) {
  failed <- biohttp::envelope(
    if (identical(res$status, "no_data")) "error" else res$status,
    source = source,
    http = res$http,
    error = res$error,
    detail = paste0(what, " failed: ", res$detail %||% res$status)
  )
  # biohttp 0.1.3 adds retry_after to the envelope, and 0.1.2's envelope()
  # does not take it, so it is copied over when the response has one.
  failed$retry_after <- res$retry_after
  failed
}
