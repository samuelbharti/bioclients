# InterPro: the protein families, domains and sites a protein matches.
#
# One GET to entry/interpro/protein/uniprot/<accession>/, keyed by UniProt
# accession, plus one more for each further page. Resolve a symbol first with
# [mygene_gene()] and read its `uniprot` column.
#
# InterPro answers an accession with no entries, such as XXXXXX, P00000 or an
# isoform, with HTTP 204 and an empty body. biohttp cannot read JSON from an
# empty body and returns an error envelope, so the client turns a first-page
# 204 into no_data.
#
# That 204 carries a `Content-Length: 117` header, which HTTP does not allow
# on a 204 (RFC 9110, section 8.6). libcurl over HTTP/2 rejects the reply with
# "Invalid HTTP header field was received", so biohttp records a transport
# failure. Three in a row open the circuit breaker for www.ebi.ac.uk, which
# then skips QuickGO, PDBe and the EBI Proteins API as well. Over HTTP/1.1 the
# 204 arrives as a 204. biohttp::get_json() cannot set the HTTP version, so
# interpro_get() builds the request with httr2 and hands it to
# biohttp::req_defaults(), biohttp::cached() and biohttp::perform(), the same
# steps get_json() takes, so retries, the cache and the breaker still apply.
#
# InterPro sends 20 entries per page unless `page_size` asks for more. `next`
# is the full URL of the following page, with a `cursor` parameter, and null
# on the last page. The client reads the cursor out of `next` and sends it to
# the same path, so every request goes to the host named in this file. Each
# cursor comes from the page before, so the pages are read one at a time.
#
# On a later page, a cursor InterPro cannot read gets HTTP 404 and a cursor
# past the last entry gets a 204. biohttp calls a 404 no_data, but the first
# page had entries, so any failure on a later page is reported as an error.
# A body with no `results` field, such as {"detail": "Timed out waiting for a
# free Elasticsearch slot"}, is an error too.
#
# Endpoint: https://www.ebi.ac.uk/interpro/api

INTERPRO_URL <- "https://www.ebi.ac.uk/interpro/api"
INTERPRO_WEB <- "https://www.ebi.ac.uk/interpro/entry/InterPro"

# The page size the client asks for. InterPro's default of 20 cuts OBSCN's 24
# entries short, and a page of 200 holds them in one request.
INTERPRO_PAGE_SIZE <- 200L

# 2 is CURL_HTTP_VERSION_1_1 in libcurl's list of HTTP versions. See the
# header.
INTERPRO_HTTP_VERSION <- 2L

# Sends one GET to InterPro over HTTP/1.1.
#
# It takes the same steps as biohttp::get_json(), with the HTTP version set
# before req_defaults(). The arguments after `query` are get_json()'s, so a
# caller's `throttle` or `max_tries` means the same thing here.
interpro_get <- function(
  path,
  query = list(),
  timeout = 15,
  max_tries = 3,
  headers = NULL,
  throttle = NULL
) {
  req <- httr2::request(INTERPRO_URL)
  req <- httr2::req_url_path_append(req, path)
  query <- query[!vapply(query, biohttp::is_blank, logical(1))]
  if (length(query) > 0) {
    req <- do.call(httr2::req_url_query, c(list(req), query))
  }
  req <- httr2::req_options(req, http_version = INTERPRO_HTTP_VERSION)
  req <- biohttp::req_defaults(
    req,
    timeout = timeout,
    max_tries = max_tries,
    headers = headers,
    throttle = throttle
  )
  key <- biohttp::cache_key(
    "InterPro",
    paste0("GET ", req$url),
    list(headers = headers)
  )
  biohttp::cached(key, function() biohttp::perform(req, "InterPro"))
}

# The locations of one entry on the protein, as the four location columns.
#
# The endpoint filters to the one protein asked for, so `proteins` holds one
# record and the first is read. Fragments are ordered by start within a
# location, and locations by their first start, so the text does not depend on
# the order InterPro sent them in.
interpro_locations <- function(record) {
  proteins <- biohttp::pluck_at(record, "proteins")
  locations <- if (length(proteins) > 0) {
    biohttp::pluck_at(proteins[[1]], "entry_protein_locations")
  }
  pieces <- character()
  firsts <- integer()
  starts <- integer()
  ends <- integer()
  for (location in locations) {
    fragments <- biohttp::pluck_at(location, "fragments")
    if (length(fragments) == 0) {
      next
    }
    from <- as.integer(col_num(fragments, "start"))
    to <- as.integer(col_num(fragments, "end"))
    usable <- !is.na(from) & !is.na(to)
    if (!any(usable)) {
      next
    }
    from <- from[usable]
    to <- to[usable]
    sorted <- order(from, to)
    pieces <- c(
      pieces,
      paste(paste0(from[sorted], "-", to[sorted]), collapse = "+")
    )
    firsts <- c(firsts, min(from))
    starts <- c(starts, from)
    ends <- c(ends, to)
  }
  if (length(pieces) == 0) {
    return(list(
      start = NA_integer_,
      end = NA_integer_,
      n_locations = 0L,
      locations = NA_character_
    ))
  }
  list(
    start = min(starts),
    end = max(ends),
    n_locations = length(pieces),
    locations = paste(pieces[order(firsts)], collapse = ", ")
  )
}

# The member databases and signatures behind one entry, as two strings.
#
# Both come from the names of the `member_databases` object, an object keyed
# by database code whose values are keyed by signature accession. JSON gives
# the keys of an object no order, so both are sorted: signatures by database
# and then by accession, so they follow the order of the database codes.
interpro_members <- function(record) {
  members <- biohttp::pluck_at(record, "metadata", "member_databases")
  databases <- sort(names(members))
  if (!is.list(members) || length(databases) == 0) {
    return(list(member_databases = NA_character_, signatures = NA_character_))
  }
  signatures <- unlist(
    lapply(databases, function(db) sort(names(members[[db]]))),
    use.names = FALSE
  )
  list(
    member_databases = paste(databases, collapse = ", "),
    signatures = if (length(signatures) == 0) {
      NA_character_
    } else {
      paste(signatures, collapse = ", ")
    }
  )
}

# The cursor InterPro put in a `next` URL, or NULL when it has none.
interpro_cursor <- function(next_url) {
  parsed <- tryCatch(httr2::url_parse(next_url), error = function(e) NULL)
  cursor <- biohttp::pluck_at(parsed, "query", "cursor")
  if (biohttp::is_blank(cursor)) NULL else as.character(cursor)[[1]]
}

#' Turn an InterPro entries response into a table
#'
#' Needs no network. One row per InterPro entry, sorted by `start`.
#'
#' @section Several locations on one row:
#' An entry can match the protein at more than one place. IPR020454 sits on
#' BRAF at 232-246, 248-268 and 269-281. The row keeps all of them:
#' `start` and `end` are the outer bounds, from the first start to the last
#' end, so for an entry with several locations they span the gaps between
#' them too. To ask whether a residue is inside an entry, read `locations`,
#' which lists each location as `start-end`, separated by `", "`. A location
#' that InterPro sends in several fragments, a discontinuous match, has its
#' fragments joined by `"+"`, as in `"47-116+220-385"`.
#'
#' @param body A parsed InterPro response from
#'   `entry/interpro/protein/uniprot/<accession>/`, or a list whose `results`
#'   holds the records of several pages.
#'
#' @return A tibble with one row per entry and these columns:
#'   * `interpro_id`: the InterPro accession, such as `"IPR000719"`.
#'   * `name`: the entry name.
#'   * `type`: the entry type as InterPro writes it, such as `family`,
#'     `domain`, `homologous_superfamily`, `repeat`, `conserved_site`,
#'     `active_site`, `binding_site` or `ptm`.
#'   * `member_databases`: the member databases whose signatures make up the
#'     entry, as InterPro's codes, sorted and separated by `", "`. The codes
#'     are the ones InterPro uses in its URLs: `pfam` is Pfam, `profile` is
#'     PROSITE profiles, `prosite` is PROSITE patterns, `ssf` is SUPERFAMILY,
#'     and `cathgene3d` is CATH-Gene3D.
#'   * `signatures`: the member-database signature accessions, such as
#'     `"PF00069"`, in the order of `member_databases`.
#'   * `start`, `end`: the first and last residue the entry covers.
#'   * `n_locations`: how many separate places the entry matches.
#'   * `locations`: each place as `start-end`, as described above.
#'   * `protein_length`: the length of the protein sequence.
#'   * `source_url`: the entry's page on the InterPro website.
#'
#'   `NULL` when there are no entries.
#'
#' @inherit interpro_entries references
#'
#' @examples
#' body <- list(results = list(list(
#'   metadata = list(
#'     accession = "IPR000719",
#'     name = "Protein kinase domain",
#'     type = "domain",
#'     member_databases = list(
#'       pfam = list(PF00069 = "Protein kinase domain"),
#'       smart = list(SM00220 = "Serine/Threonine protein kinases")
#'     )
#'   ),
#'   proteins = list(list(
#'     protein_length = 766,
#'     entry_protein_locations = list(list(
#'       fragments = list(list(start = 457, end = 717))
#'     ))
#'   ))
#' )))
#' interpro_parse_entries(body)
#'
#' @export
interpro_parse_entries <- function(body) {
  records <- biohttp::pluck_at(body, "results")
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  interpro_id <- col_chr(records, "metadata", "accession")
  keep <- !is.na(interpro_id) & nzchar(interpro_id)
  if (!any(keep)) {
    return(NULL)
  }
  # Subset once, outside tibble(). Inside it, `interpro_id` names the column
  # just built, so interpro_id[keep] there would subset the kept ids a second
  # time.
  kept <- interpro_id[keep]
  records <- records[keep]
  spans <- lapply(records, interpro_locations)
  members <- lapply(records, interpro_members)
  length_of <- function(record) {
    proteins <- biohttp::pluck_at(record, "proteins")
    if (length(proteins) == 0) {
      return(NA_integer_)
    }
    as.integer(num_at(proteins[[1]], "protein_length"))
  }
  out <- tibble::tibble(
    interpro_id = kept,
    name = trimws(col_chr(records, "metadata", "name")),
    type = col_chr(records, "metadata", "type"),
    member_databases = vapply(
      members,
      function(m) m$member_databases,
      character(1)
    ),
    signatures = vapply(members, function(m) m$signatures, character(1)),
    start = vapply(spans, function(s) s$start, integer(1)),
    end = vapply(spans, function(s) s$end, integer(1)),
    n_locations = vapply(spans, function(s) s$n_locations, integer(1)),
    locations = vapply(spans, function(s) s$locations, character(1)),
    protein_length = vapply(records, length_of, integer(1)),
    source_url = paste0(INTERPRO_WEB, "/", kept, "/")
  )
  out[order(out$start, out$interpro_id), , drop = FALSE]
}

#' InterPro entries for a UniProt accession
#'
#' The protein families, domains, homologous superfamilies, repeats and sites
#' InterPro matches on a protein, with where each one sits on the sequence.
#'
#' Member-database signatures that belong to no InterPro entry are not
#' returned. InterPro lists them at
#' `entry/unintegrated/protein/uniprot/<accession>/`.
#'
#' InterPro sends its entries in pages of 200, and every page is read in turn,
#' up to `max_pages`, because each page names the next. When `max_pages` stops
#' the paging early, the result stays `ok` and `detail` gives the number of
#' entries read and the total. If a later page fails, the call returns an
#' envelope with that page's status and no table. A page that names a page
#' already read, or a read whose number of entries does not match the count
#' InterPro gave, returns an `error` and no table.
#'
#' @section Compared with uniprot_features():
#' [uniprot_features()] returns the sequence features UniProtKB curates for
#' the protein: domains, regions, motifs and sites, each with UniProt's own
#' description and its begin and end. This function returns InterPro's
#' classification of the protein: each row is an InterPro entry, with its
#' `IPR` accession, its type, and the member-database signatures (Pfam,
#' SMART, PROSITE, PANTHER and others) behind it. [uniprot_features()] has
#' no feature type for a family or a homologous superfamily, and the
#' signatures say which models matched. Where both describe the same region,
#' the positions can differ: for BRAF (P15056) UniProt puts the
#' phorbol-ester/DAG-type zinc finger at 234-280 and InterPro puts IPR002219
#' at 234-281, and UniProt marks residue 576 as the active site where
#' InterPro's active-site entry, IPR008271, covers 572-584.
#'
#' @section Licence:
#' InterPro's licence page says that the InterPro, Pfam, PRINTS and SFLD
#' downloadable data on the InterPro website is available under CC0 1.0
#' Universal, a public domain dedication. The same page says that the
#' signature collections of other member databases may be under different
#' terms, and asks users to cite InterPro and the member databases they use.
#' See <https://interpro-documentation.readthedocs.io/en/latest/license.html>.
#'
#' @section Rate limit and timeouts:
#' InterPro states no rate limit, so no `throttle` is applied by default. Its
#' FAQ says that a request running longer than a few minutes is moved to the
#' background and answered with HTTP 408, and that the data becomes available
#' later. biohttp returns a 408 as a `timeout` envelope; asking again later
#' can get the answer.
#'
#' @param accession One UniProt accession, for example `"P15056"`. A trailing
#'   version (`"P15056.255"`, the form VEP writes) is dropped. An isoform
#'   suffix (`"P04637-2"`) is kept, and gives `no_data`, because InterPro lists
#'   entries for canonical sequences only. Any other punctuation makes the
#'   accession unusable and gives `no_data`. More than one value is an error.
#' @param max_pages The most pages to read, at 200 entries a page, which caps
#'   the number of requests. A whole number, 1 or more.
#' @param ... `timeout`, `max_tries`, `headers` or `throttle`, which mean
#'   what they mean in [biohttp::get_json()].
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [interpro_parse_entries()]: `interpro_id`, `name`, `type`,
#'   `member_databases`, `signatures`, `start`, `end`, `n_locations`,
#'   `locations`, `protein_length` and `source_url`. `no_data` when InterPro
#'   has no entries for the accession.
#'
#' @references
#' Blum et al. (2025). InterPro: the protein sequence classification resource
#' in 2025. Nucleic Acids Research 53(D1), D444-D456.
#' \doi{10.1093/nar/gkae1082}
#'
#' Service documentation: <https://www.ebi.ac.uk/interpro/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(interpro_entries("P15056"))
#' }
#'
#' @export
interpro_entries <- function(accession, max_pages = 10, ...) {
  if (
    !is.numeric(max_pages) ||
      length(max_pages) != 1 ||
      !is.finite(max_pages) ||
      max_pages < 1 ||
      max_pages != round(max_pages)
  ) {
    stop("max_pages has to be a whole number, 1 or more", call. = FALSE)
  }
  cleaned <- clean_accession(accession)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "InterPro",
      detail = "no usable UniProt accession was supplied"
    ))
  }
  path <- paste0("entry/interpro/protein/uniprot/", cleaned, "/")
  records <- list()
  cursor <- NULL
  used <- character()
  first <- NULL
  page <- 0L
  repeat {
    page <- page + 1L
    res <- interpro_get(
      path,
      query = list(page_size = INTERPRO_PAGE_SIZE, cursor = cursor),
      ...
    )
    if (page == 1L && identical(res$http, 204L)) {
      return(biohttp::status_no_data(
        source = "InterPro",
        http = res$http,
        detail = if (grepl("-", cleaned, fixed = TRUE)) {
          paste0(
            "InterPro has no entries for ",
            cleaned,
            ". It lists entries for canonical sequences, not isoforms."
          )
        } else {
          paste0("InterPro has no entries for ", cleaned)
        }
      ))
    }
    if (page > 1L && !isTRUE(res$ok)) {
      # A 404 or a 204 here is not "no entries": the first page had some. Any
      # other failure keeps its own status, so a timeout still reads as one.
      failed <- biohttp::envelope(
        if (identical(res$status, "no_data")) "error" else res$status,
        source = "InterPro",
        http = res$http,
        error = res$error,
        detail = paste0(
          "page ",
          page,
          " of InterPro's entries for ",
          cleaned,
          " failed: ",
          res$detail %||% res$status
        )
      )
      # biohttp 0.1.3 adds retry_after to the envelope, and 0.1.2's envelope()
      # does not take it, so it is copied over when the response has one.
      failed$retry_after <- res$retry_after
      return(failed)
    }
    if (!isTRUE(res$ok)) {
      return(res)
    }
    if (is.null(first)) {
      first <- res
    }
    if (!is.list(res$data) || !("results" %in% names(res$data))) {
      said <- biohttp::pluck_at(res$data, "detail")
      return(biohttp::status_error(
        source = "InterPro",
        http = res$http,
        detail = paste0(
          "InterPro sent a page with no results",
          if (biohttp::is_blank(said)) "" else paste0(": ", said[[1]])
        )
      ))
    }
    records <- c(records, biohttp::pluck_at(res$data, "results"))
    # More entries than the first page's count means a page came back twice
    # or the pages do not belong together.
    count <- num_at(first$data, "count")
    if (!is.na(count) && length(records) > count) {
      return(biohttp::status_error(
        source = "InterPro",
        http = res$http,
        detail = paste0(
          "InterPro sent ",
          length(records),
          " entries for ",
          cleaned,
          " by page ",
          page,
          ", more than its count of ",
          count
        )
      ))
    }
    next_url <- biohttp::pluck_at(res$data, "next")
    if (biohttp::is_blank(next_url) || page >= max_pages) {
      break
    }
    cursor <- interpro_cursor(next_url)
    if (is.null(cursor)) {
      return(biohttp::status_error(
        source = "InterPro",
        http = res$http,
        detail = paste0(
          "InterPro named a next page with no cursor in it: ",
          next_url[[1]]
        )
      ))
    }
    # A cursor sent before would get the cached page again, and the table
    # would hold its entries twice.
    if (cursor %in% used) {
      return(biohttp::status_error(
        source = "InterPro",
        http = res$http,
        detail = paste0(
          "InterPro named the same next page twice for ",
          cleaned,
          ", cursor ",
          cursor
        )
      ))
    }
    used <- c(used, cursor)
  }
  # The last page came and the entries fall short of the count, so a page
  # came back with fewer entries than it had.
  count <- num_at(first$data, "count")
  if (biohttp::is_blank(next_url) && !is.na(count) && length(records) < count) {
    return(biohttp::status_error(
      source = "InterPro",
      http = res$http,
      detail = paste0(
        "InterPro sent ",
        length(records),
        " entries for ",
        cleaned,
        " over ",
        page,
        " page(s), fewer than its count of ",
        count
      )
    ))
  }
  parsed <- interpro_parse_entries(list(results = records))
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "InterPro",
      http = first$http,
      detail = paste0("InterPro has no entries for ", cleaned)
    ))
  }
  # When max_pages stops the paging early, the result stays ok and `detail`
  # gives the number of entries read.
  detail <- NULL
  if (!biohttp::is_blank(next_url)) {
    total <- num_at(first$data, "count")
    detail <- paste0(
      "read ",
      length(records),
      if (is.na(total)) "" else paste0(" of ", total),
      " entries, because max_pages = ",
      max_pages,
      " stopped the paging. Raise max_pages to read the rest."
    )
  }
  biohttp::envelope(
    "ok",
    data = parsed,
    source = "InterPro",
    http = first$http,
    detail = detail
  )
}
