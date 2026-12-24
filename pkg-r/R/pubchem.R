# PubChem PUG-REST: identity and properties of small molecules.
#
# GET compound/name/property/<tags>/JSON or compound/cid/property/<tags>/JSON.
# The PUG-REST grammar takes a comma-separated list of CIDs but only one name,
# so each name is its own request, sent through biohttp::get_json_many()
# under the throttle, and the CIDs go in lists of up to `chunk_size`.
#
# Names carry commas, slashes and spaces: 2,4-dinitrophenol,
# N,N-dimethylformamide, imatinib mesylate. The name goes in the `name` query
# parameter, which httr2 percent-encodes, so nothing in a name can change the
# path. PubChem answers `?name=` the same way it answers the path form.
#
# The property table names the SMILES tags `SMILES`, with stereochemistry and
# isotopes, and `ConnectivitySMILES`, connectivity only. A request for the
# older CanonicalSMILES or IsomericSMILES is answered under the new keys, so
# the client asks for the new names. `MolecularWeight` arrives as a string,
# such as "180.16".
#
# A CID list is answered in the order sent, with HTTP 200, and an unknown CID
# comes back in its place as a record that holds only `CID`, so records are
# matched to inputs by CID. PubChem reads a CID as a signed 32-bit integer:
# 2147483648 comes back as -2147483648, and a CID below 1 or of 4294967296 or
# more fails the whole list with HTTP 400 and "Invalid ID".
#
# A query of 8892 characters gets HTTP 414, and one of 7999 is answered. httr2
# writes each comma as %2C, and 500 ten-digit CIDs written that way make 6497
# characters, so `chunk_size` is at most 500.
#
# PubChem reports usage in an X-Throttling-Control header on every response.
# A biohttp envelope carries no headers, so the client does not read it.
#
# Docs: https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest
# Limits: https://pubchem.ncbi.nlm.nih.gov/docs/programmatic-access

PUBCHEM_URL <- "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PUBCHEM_WEB <- "https://pubchem.ncbi.nlm.nih.gov/compound"

# The property tags asked for, by their current names. See the header on
# CanonicalSMILES.
PUBCHEM_PROPERTIES <- paste(
  "Title",
  "MolecularFormula",
  "MolecularWeight",
  "SMILES",
  "ConnectivitySMILES",
  "InChIKey",
  "IUPACName",
  sep = ","
)

# The documented 5 requests a second.
PUBCHEM_THROTTLE <- list(capacity = 5, fill_time_s = 1)

# CIDs per request, and the most allowed. See the header on HTTP 414.
PUBCHEM_CID_CHUNK <- 200L
PUBCHEM_CID_MAX_CHUNK <- 500L

# The largest CID PubChem takes. See the header on out-of-range CIDs.
PUBCHEM_MAX_CID <- 2147483647

#' Turn a PubChem property table into a compound table
#'
#' Needs no network. Reads the `PropertyTable` that PUG-REST returns for a
#' compound property request, by name or by CID.
#'
#' A record that holds only its `CID` is dropped. That is how PubChem answers
#' an unknown CID inside a list. `SMILES` and `ConnectivitySMILES` are read
#' first, and `IsomericSMILES` and `CanonicalSMILES`, the older names, when a
#' record has only those.
#'
#' @param body A parsed PUG-REST property table response.
#'
#' @return A tibble with one row per compound, in PubChem's order: `cid`
#'   (integer), `title`, `molecular_formula`, `molecular_weight` (numeric, in
#'   g/mol), `smiles` (with stereochemistry and isotopes),
#'   `connectivity_smiles` (connectivity only), `inchikey`, `iupac_name`, and
#'   `source_url`, the compound's PubChem page. `NULL` when the body has no
#'   compound, such as the `Fault` body of a name PubChem does not know.
#'
#' @inherit pubchem_compounds references
#'
#' @examples
#' body <- list(PropertyTable = list(Properties = list(
#'   list(
#'     CID = 5793L,
#'     MolecularFormula = "C6H12O6",
#'     MolecularWeight = "180.16",
#'     ConnectivitySMILES = "C(C1C(C(C(C(O1)O)O)O)O)O",
#'     InChIKey = "WQZGKKKJIJFFOK-GASJEMHNSA-N",
#'     Title = "D-Glucose"
#'   ),
#'   list(CID = 999999999L)
#' )))
#' pubchem_parse_properties(body)
#'
#' @export
pubchem_parse_properties <- function(body) {
  records <- biohttp::pluck_at(body, "PropertyTable", "Properties")
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  cid <- vapply(records, pubchem_record_cid, integer(1))
  has_properties <- vapply(
    records,
    function(rec) length(setdiff(names(rec), "CID")) > 0,
    logical(1)
  )
  keep <- !is.na(cid) & has_properties
  if (!any(keep)) {
    return(NULL)
  }
  records <- records[keep]
  # Subset once, outside tibble(), where `cid` would name the new column.
  kept <- cid[keep]
  tibble::tibble(
    cid = kept,
    title = col_chr(records, "Title"),
    molecular_formula = col_chr(records, "MolecularFormula"),
    # PubChem sends it as a string. See the header.
    molecular_weight = suppressWarnings(col_num(records, "MolecularWeight")),
    smiles = pubchem_first_key(records, c("SMILES", "IsomericSMILES")),
    connectivity_smiles = pubchem_first_key(
      records,
      c("ConnectivitySMILES", "CanonicalSMILES")
    ),
    inchikey = col_chr(records, "InChIKey"),
    iupac_name = col_chr(records, "IUPACName"),
    source_url = paste0(PUBCHEM_WEB, "/", kept)
  )
}

# The CID of one record as an integer, or NA when it is absent or not a CID
# PubChem could have, such as the -2147483648 it echoes for 2147483648.
pubchem_record_cid <- function(rec) {
  value <- biohttp::pluck_at(rec, "CID")
  if (is.null(value) || length(value) == 0) {
    return(NA_integer_)
  }
  value <- suppressWarnings(as.numeric(value[[1]]))
  if (is.na(value) || value < 1 || value > PUBCHEM_MAX_CID) {
    return(NA_integer_)
  }
  as.integer(value)
}

# One character column from the first of several keys a record has. Used for
# the SMILES columns, which have a current and an older key.
pubchem_first_key <- function(records, keys) {
  out <- rep(NA_character_, length(records))
  for (key in keys) {
    missing <- is.na(out)
    if (!any(missing)) {
      break
    }
    out[missing] <- col_chr(records[missing], key)
  }
  out
}

# A name as it is sent, or NA. Trimmed and nothing more: PubChem matches the
# whole name, and the query string encodes every character.
pubchem_clean_name <- function(name) {
  if (length(name) != 1 || biohttp::is_blank(name)) {
    return(NA_character_)
  }
  trimws(as.character(name))
}

# A CID as it is sent, or NA. Takes 2244, "2244", "CID2244" or "CID:2244".
# Only a whole number from 1 to 2147483647 passes. See the header on
# out-of-range CIDs.
pubchem_clean_cid <- function(cid) {
  if (length(cid) != 1 || biohttp::is_blank(cid)) {
    return(NA_character_)
  }
  digits <- if (is.numeric(cid)) {
    # format() keeps 7 significant digits and would round 1234567.6 to the
    # whole CID 1234568, so a fraction is refused first.
    if (!is.finite(cid) || cid != round(cid)) {
      return(NA_character_)
    }
    formatC(cid, format = "f", digits = 0)
  } else {
    sub("^CID[:[:space:]]*", "", trimws(as.character(cid)), ignore.case = TRUE)
  }
  if (!grepl("^[0-9]+$", digits)) {
    return(NA_character_)
  }
  value <- as.numeric(digits)
  if (value < 1 || value > PUBCHEM_MAX_CID) {
    return(NA_character_)
  }
  as.character(as.integer(value))
}

# The caller's input as a string, for the `query` column. A number is written
# without scientific notation and with 15 significant digits, so 1e6 reads
# 1000000 and 1234567.6 keeps its fraction.
pubchem_query_label <- function(x) {
  if (length(x) != 1 || is.na(x)) {
    return(NA_character_)
  }
  if (is.numeric(x)) {
    return(format(x, scientific = FALSE, trim = TRUE, digits = 15))
  }
  as.character(x)
}

# A row of NA for an input that matched nothing, failed, or was never sent.
pubchem_empty_row <- function() {
  tibble::tibble(
    cid = NA_integer_,
    title = NA_character_,
    molecular_formula = NA_character_,
    molecular_weight = NA_real_,
    smiles = NA_character_,
    connectivity_smiles = NA_character_,
    inchikey = NA_character_,
    iupac_name = NA_character_,
    source_url = NA_character_
  )
}

# The property columns for a set of inputs, as a list of vectors. `at` gives,
# for each input, the row of `parsed` that holds its compound, or NA for an
# input with none, which gets NA in every column. `parsed` is NULL when the
# request returned no compound, and `empty` is pubchem_empty_row(), which
# gives the NA of each column its type.
pubchem_pick <- function(parsed, at, empty) {
  lapply(as.list(parsed %||% empty), function(column) column[at])
}

# Joins the lists pubchem_pick() made, one per request, into one list with a
# vector per column.
pubchem_bind_columns <- function(parts) {
  fields <- names(parts[[1]])
  columns <- lapply(fields, function(field) {
    unlist(lapply(parts, `[[`, field), use.names = FALSE)
  })
  names(columns) <- fields
  columns
}

# chunk_size has to keep a CID list under the URL limit. It is checked before
# any request.
pubchem_check_chunk_size <- function(chunk_size) {
  usable <- is.numeric(chunk_size) &&
    length(chunk_size) == 1 &&
    !is.na(chunk_size) &&
    chunk_size >= 1 &&
    chunk_size <= PUBCHEM_CID_MAX_CHUNK
  if (!usable) {
    stop(
      "chunk_size has to be between 1 and ",
      PUBCHEM_CID_MAX_CHUNK,
      ", the most CIDs that fit in one PubChem request",
      call. = FALSE
    )
  }
  invisible(chunk_size)
}

# The status a row gets from the request its input went out in. A 404 is
# PubChem saying it has no such compound, which is an answer.
pubchem_request_status <- function(res) {
  if (isTRUE(res$ok) || identical(res$status, "no_data")) {
    "ok"
  } else {
    as.character(res$status %||% "error")
  }
}

#' Look up compounds by name or PubChem CID
#'
#' Returns the identity and main properties of small molecules, drugs and
#' metabolites from PubChem: CID, title, formula, molecular weight, SMILES,
#' InChIKey and IUPAC name. One row per input, in input order.
#'
#' @section Names and CIDs:
#' PubChem takes one name per request, so `type = "name"` makes one request
#' per distinct name, paced by `throttle`. A name is matched whole and without
#' regard to case: `"IMATINIB"` finds imatinib, and `"imatinib mesylate"` is a
#' different compound. `type = "cid"` sends up to `chunk_size` CIDs in one
#' request. A CID can be written `2244`, `"2244"`, `"CID2244"` or
#' `"CID:2244"`, and has to be a whole number from 1 to 2147483647. PubChem
#' refuses a whole request that holds a CID outside that range, so such a CID
#' is never sent and its row has `status` `"no_data"`.
#'
#' @section A name that matches several compounds:
#' A name can match several CIDs: `"heme"` matches six. The first CID PubChem
#' lists is kept, which its PUG-REST tutorial calls the best match to that
#' name. For `"heme"` that is Hemin, CID 26945, and the record titled Heme,
#' CID 4973, is second. `n_matches` says how many compounds PubChem returned
#' for the name. A value above 1 means the row may be for a different compound
#' from the one you meant.
#'
#' @section Missing rows and failed requests:
#' A name or CID that PubChem does not know is a row of `NA` with `n_matches`
#' 0 and `status` `"ok"`. A request that failed gives a row of `NA` per input
#' it carried, and `status` on those rows is the failing envelope's status,
#' such as `"error"` for the HTTP 503 PubChem sends when it is over its
#' limits. A blank or unusable input is never sent, and its row has `status`
#' `"no_data"`. Only when every request failed is the first failing envelope
#' returned instead of a table.
#'
#' @section Rate limit:
#' PubChem asks that no user make more than 5 requests a second, and rejects
#' requests over its limits with HTTP 503. The default `throttle` keeps to 5
#' a second. PubChem may change its limits when demand is high. For large
#' volumes, PubChem points to its download services, which it calls more
#' efficient than many requests:
#' <https://pubchem.ncbi.nlm.nih.gov/docs/downloads>.
#'
#' @section Reuse terms:
#' PubChem's data comes from hundreds of contributors. Its download page says
#' that "a data source may provide explicit data license information" and
#' that one "should check with the PubChem data source for the most current
#' data licensing information". Its data submission policy says that "some
#' contributed information in the PubChem archive may be copyrighted" and
#' that compliance with any copyright restrictions "is the responsibility of
#' PubChem users". See
#' <https://pubchem.ncbi.nlm.nih.gov/docs/data-submission-policy>.
#'
#' @param ids Compound names, such as `"glucose"` or `"imatinib"`, or PubChem
#'   CIDs, such as `5793` or `"CID5291"`, as set by `type`. Numeric `ids` are
#'   CIDs and need `type = "cid"`.
#' @param type `"name"` or `"cid"`, what `ids` holds.
#' @param throttle A throttle spec, see [biohttp::req_defaults()]. Defaults to
#'   PubChem's documented 5 requests a second.
#' @param chunk_size CIDs per request, at most 500. Used when `type` is
#'   `"cid"`.
#' @param ... Passed to [biohttp::get_json_many()], for example `max_active`.
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per entry
#'   in `ids`, in the same order: `query`, the input as given, then the columns
#'   of [pubchem_parse_properties()] (`cid`, `title`, `molecular_formula`,
#'   `molecular_weight`, `smiles`, `connectivity_smiles`, `inchikey`,
#'   `iupac_name`, `source_url`), then `n_matches` and `status`. `n_matches`
#'   is the number of compounds PubChem returned for the input, 0 for a miss
#'   and `NA` for an input that was not sent or whose request failed.
#'   `status` is `"ok"` for a row whose request was answered, the failing
#'   envelope's status for a row whose request failed, and `"no_data"` for an
#'   input that was never sent. `no_data` when no input is usable.
#'
#' @references
#' Kim et al. (2025). PubChem 2025 update. Nucleic Acids Research 53(D1),
#' D1516-D1525. \doi{10.1093/nar/gkae1059}
#'
#' Kim et al. (2018). An update on PUG-REST: RESTful interface for
#' programmatic access to PubChem. Nucleic Acids Research 46(W1), W563-W570.
#' \doi{10.1093/nar/gky294}
#'
#' Service documentation: <https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(pubchem_compounds(c("glucose", "imatinib")))
#' biohttp::body_or_null(pubchem_compounds(c(5793, 5291), type = "cid"))
#' }
#'
#' @export
pubchem_compounds <- function(
  ids,
  type = c("name", "cid"),
  throttle = PUBCHEM_THROTTLE,
  chunk_size = PUBCHEM_CID_CHUNK,
  ...
) {
  type <- match.arg(type)
  # A number sent as a name is looked up as the text "2244", and 1e5 as
  # "1e+05", so numeric ids need type = "cid". A list is checked item by item.
  if (
    type == "name" &&
      (is.numeric(ids) || any(vapply(as.list(ids), is.numeric, logical(1))))
  ) {
    stop(
      "`ids` holds numbers, which PubChem reads as CIDs. ",
      "Pass type = \"cid\" to look them up.",
      call. = FALSE
    )
  }
  if (type == "cid") {
    pubchem_check_chunk_size(chunk_size)
  }
  ids <- ids %||% character()
  clean <- if (type == "cid") pubchem_clean_cid else pubchem_clean_name
  keys <- vapply(ids, clean, character(1), USE.NAMES = FALSE)
  usable <- unique(keys[!is.na(keys)])
  if (length(usable) == 0) {
    return(biohttp::status_no_data(
      source = "PubChem",
      detail = paste0("no usable compound ", type, " was supplied")
    ))
  }

  found <- if (type == "cid") {
    pubchem_fetch_cids(usable, chunk_size, throttle, ...)
  } else {
    pubchem_fetch_names(usable, throttle, ...)
  }
  if (!is.null(found$failed)) {
    return(found$failed)
  }

  # The table is made once, from whole columns. `at` is the place of each
  # input among the names or CIDs sent, and NA for an input never sent, which
  # gets NA in every column and the status no_data.
  at <- match(keys, found$key)
  status <- found$status[at]
  status[is.na(at)] <- "no_data"
  columns <- c(
    list(
      query = vapply(
        seq_along(keys),
        function(i) pubchem_query_label(ids[[i]]),
        character(1)
      )
    ),
    lapply(found$columns, function(column) column[at]),
    list(n_matches = found$n_matches[at], status = status)
  )
  out <- tibble::as_tibble(columns)
  biohttp::status_ok(data = out, source = "PubChem")
}

# One request per name. Returns `key`, the names sent, with `columns`, the
# property columns, `n_matches` and `status`, each with one element per name.
# Returns `failed`, the first failing envelope, when every request failed.
pubchem_fetch_names <- function(wanted, throttle, ...) {
  results <- biohttp::get_json_many(
    PUBCHEM_URL,
    path = paste0("compound/name/property/", PUBCHEM_PROPERTIES, "/JSON"),
    queries = lapply(wanted, function(name) list(name = name)),
    source = "PubChem",
    throttle = throttle,
    ...
  )
  statuses <- vapply(results, pubchem_request_status, character(1))
  if (all(statuses != "ok")) {
    return(list(failed = results[[1]]))
  }
  empty <- pubchem_empty_row()
  n_matches <- rep(NA_integer_, length(wanted))
  parts <- lapply(seq_along(wanted), function(i) {
    parsed <- if (isTRUE(results[[i]]$ok)) {
      pubchem_parse_properties(results[[i]]$data)
    }
    # A failed request leaves the count NA. A name PubChem does not know has
    # a count of 0.
    if (statuses[[i]] == "ok") {
      n_matches[[i]] <<- if (is.null(parsed)) 0L else nrow(parsed)
    }
    # PubChem lists its best match for the name first.
    pubchem_pick(parsed, if (is.null(parsed)) NA_integer_ else 1L, empty)
  })
  list(
    key = wanted,
    columns = pubchem_bind_columns(parts),
    n_matches = n_matches,
    status = unname(statuses)
  )
}

# Sends the CIDs in chunks, and returns the same shape as
# pubchem_fetch_names(), with one element per CID.
pubchem_fetch_cids <- function(cids, chunk_size, throttle, ...) {
  chunks <- split(cids, ceiling(seq_along(cids) / chunk_size))
  results <- biohttp::get_json_many(
    PUBCHEM_URL,
    path = paste0("compound/cid/property/", PUBCHEM_PROPERTIES, "/JSON"),
    queries = lapply(chunks, function(chunk) {
      list(cid = paste(chunk, collapse = ","))
    }),
    source = "PubChem",
    throttle = throttle,
    ...
  )
  statuses <- vapply(results, pubchem_request_status, character(1))
  if (all(statuses != "ok")) {
    return(list(failed = results[[1]]))
  }
  empty <- pubchem_empty_row()
  n_matches <- vector("list", length(chunks))
  parts <- lapply(seq_along(chunks), function(i) {
    parsed <- if (isTRUE(results[[i]]$ok)) {
      pubchem_parse_properties(results[[i]]$data)
    }
    # Records are matched by CID, not by position. See the header on
    # unknown CIDs.
    at <- if (is.null(parsed)) {
      rep(NA_integer_, length(chunks[[i]]))
    } else {
      match(as.integer(chunks[[i]]), parsed$cid)
    }
    # A failed chunk leaves the count NA. A CID PubChem does not know has a
    # count of 0.
    n_matches[[i]] <<- if (statuses[[i]] != "ok") {
      rep(NA_integer_, length(at))
    } else {
      as.integer(!is.na(at))
    }
    pubchem_pick(parsed, at, empty)
  })
  list(
    key = unlist(chunks, use.names = FALSE),
    columns = pubchem_bind_columns(parts),
    n_matches = unlist(n_matches, use.names = FALSE),
    status = rep(unname(statuses), lengths(chunks))
  )
}
