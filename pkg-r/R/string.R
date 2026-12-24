# STRING: protein-protein interaction.
#
# The file covers the interaction partners of one gene, the network within a
# list of genes, and the identifier map that the network edges need.
#
# Endpoint: https://string-db.org/api

STRING_URL <- "https://string-db.org/api"
STRING_WEB <- "https://string-db.org/cgi/network"
STRING_HUMAN <- 9606L

# required_score is on STRING's 0-1000 scale. 700 is its own "high confidence"
# threshold.
STRING_MIN_SCORE <- 700L

# Identifiers per network call, so the query URL stays bounded. A caller that
# exceeds it gets `truncated = TRUE` and a count of the dropped genes, because a
# gene that was never queried should not read as a gene measured to have no
# partners.
STRING_MAX_NODES <- 500L

#' Turn STRING interaction-partner rows into a table
#'
#' Needs no network. Sorted by combined score, strongest first.
#'
#' @param body A parsed STRING `interaction_partners` response, a JSON array.
#'
#' @return A tibble of `partner`, `score`, the four evidence channels
#'   `experimental`, `database`, `coexpression`, and `textmining`, and
#'   `matched`. `matched` is STRING's own name for the protein the partners
#'   belong to, the same on every row. It differs from the queried name when
#'   STRING resolved an identifier, an older or newer symbol, or a name it
#'   does not hold. `NULL` when there are no partners.
#'
#' @inherit string_partners references
#'
#' @examples
#' body <- list(list(
#'   preferredName_A = "TP53", preferredName_B = "SFN", score = 0.999,
#'   escore = 0.981, dscore = 0.75, ascore = 0, tscore = 0.859
#' ))
#' string_parse_partners(body)
#'
#' @export
string_parse_partners <- function(body) {
  if (is.null(body) || !is.list(body) || length(body) == 0) {
    return(NULL)
  }
  out <- tibble::tibble(
    partner = col_chr(body, "preferredName_B"),
    score = col_num(body, "score"),
    experimental = col_num(body, "escore"),
    database = col_num(body, "dscore"),
    coexpression = col_num(body, "ascore"),
    textmining = col_num(body, "tscore"),
    matched = col_chr(body, "preferredName_A")
  )
  out[order(-out$score), , drop = FALSE]
}

#' Turn a STRING network response into an edge table
#'
#' Needs no network. Edge endpoints come back in STRING's `preferredName` space;
#' see [string_reconcile_edges()] for why that matters.
#'
#' @param body A parsed STRING `network` response, a JSON array of edges.
#'
#' @return A tibble of `gene_a`, `gene_b`, and `score`, upper-cased. A zero-row
#'   tibble when there are no edges, because "no high-confidence edges" is a real
#'   answer about the set.
#'
#' @inherit string_partners references
#'
#' @examples
#' body <- list(list(
#'   preferredName_A = "TP53", preferredName_B = "NF1", score = 0.88
#' ))
#' string_parse_network(body)
#'
#' @export
string_parse_network <- function(body) {
  empty <- tibble::tibble(
    gene_a = character(),
    gene_b = character(),
    score = numeric()
  )
  if (is.null(body) || !is.list(body) || length(body) == 0) {
    return(empty)
  }
  gene_a <- toupper(col_chr(body, "preferredName_A"))
  gene_b <- toupper(col_chr(body, "preferredName_B"))
  score <- col_num(body, "score")
  keep <- !is.na(gene_a) & !is.na(gene_b) & nzchar(gene_a) & nzchar(gene_b)
  tibble::tibble(
    gene_a = gene_a[keep],
    gene_b = gene_b[keep],
    score = score[keep]
  )
}

#' Turn a STRING identifier-map response into a table
#'
#' Needs no network. One row per queried identifier.
#'
#' @param body A parsed STRING `get_string_ids` response, a JSON array.
#'
#' @return A tibble of `query`, `preferred`, and `string_id`, with `query` and
#'   `preferred` upper-cased.
#'
#' @inherit string_partners references
#'
#' @examples
#' body <- list(list(
#'   queryItem = "SEPTIN9", preferredName = "SEPT9",
#'   stringId = "9606.ENSP00000329125"
#' ))
#' string_parse_ids(body)
#'
#' @export
string_parse_ids <- function(body) {
  empty <- tibble::tibble(
    query = character(),
    preferred = character(),
    string_id = character()
  )
  if (is.null(body) || !is.list(body) || length(body) == 0) {
    return(empty)
  }
  query <- toupper(col_chr(body, "queryItem"))
  preferred <- toupper(col_chr(body, "preferredName"))
  keep <- !is.na(query) & nzchar(query) & !is.na(preferred) & nzchar(preferred)
  out <- tibble::tibble(
    query = query[keep],
    preferred = preferred[keep],
    string_id = col_chr(body, "stringId")[keep]
  )
  out[!duplicated(out$query), , drop = FALSE]
}

#' Rewrite edge endpoints back into the queried symbol space
#'
#' Needs no network.
#'
#' STRING's canonical `preferredName` lags HGNC. Query `SEPTIN9` and the edges
#' come back naming `SEPT9`, and the `network` endpoint does not echo the query
#' term. A caller matching edges against the symbols it asked about finds
#' nothing for that gene and records it as having no partners, which looks the
#' same as a real isolate.
#'
#' Passing the map from [string_map_ids()] through here translates the endpoints
#' back. An endpoint with no mapping is left alone, and an empty map leaves the
#' edges untouched.
#'
#' Every row of the map is used as given. STRING also maps a name it does not
#' hold to another gene (`TERC` maps to GAR1), and such a row labels the edges
#' of GAR1 as TERC. Drop a row from the map to keep STRING's name on those
#' edges.
#'
#' @param edges An edge tibble from [string_parse_network()].
#' @param id_map An identifier map from [string_parse_ids()], or `NULL`.
#'
#' @return The edge tibble, with endpoints translated where a mapping existed.
#'
#' @inherit string_partners references
#'
#' @examples
#' edges <- tibble::tibble(gene_a = "SEPT9", gene_b = "TP53", score = 0.9)
#' map <- tibble::tibble(
#'   query = "SEPTIN9", preferred = "SEPT9", string_id = "9606.ENSP00000329125"
#' )
#' string_reconcile_edges(edges, map)
#'
#' @export
string_reconcile_edges <- function(edges, id_map) {
  if (is.null(id_map) || nrow(id_map) == 0 || nrow(edges) == 0) {
    return(edges)
  }
  lookup <- stats::setNames(id_map$query, id_map$preferred)
  translate <- function(x) {
    hit <- unname(lookup[x])
    ifelse(is.na(hit), x, hit)
  }
  edges$gene_a <- translate(edges$gene_a)
  edges$gene_b <- translate(edges$gene_b)
  edges
}

# Clean a symbol set down to what STRING will accept, upper-cased and unique.
string_symbols <- function(symbols) {
  syms <- toupper(trimws(as.character(symbols %||% character())))
  unique(syms[
    !is.na(syms) & nzchar(syms) & grepl("^[A-Za-z0-9._-]+$", syms)
  ])
}

# TRUE when the name STRING gives a protein is the queried name, without case.
string_same_name <- function(query, preferred) {
  !is.na(preferred) & toupper(query) == toupper(preferred)
}

# The forms of an input that is an identifier and not a gene name: a STRING id
# (9606.ENSP00000269305), an Ensembl gene, transcript or protein id, and a
# UniProt accession. STRING resolves an identifier to its protein, whose name
# is another string by nature, so a different name there is no sign of a
# wrong match.
#
# A few gene symbols have the form of a UniProt accession (B3GAT1, P2RY12)
# and count as identifiers.
STRING_ID_FORMS <- c(
  "^[0-9]+\\.[A-Z0-9_.-]+$",
  "^ENS[A-Z]*[GTP][0-9]{11}(\\.[0-9]+)?$",
  "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$"
)

# An open reading frame name, such as C6orf8. Many of these have the form of
# a UniProt accession and are older names that STRING matches to another
# protein (C6orf8, a previous symbol of EGFL8, gives PPT2). They are read as
# names.
STRING_ORF_NAME <- "^C[0-9XY]+ORF[0-9]+[A-Z]?$"

string_is_identifier <- function(x) {
  x <- toupper(x)
  fits <- Reduce(`|`, lapply(STRING_ID_FORMS, grepl, x = x), logical(length(x)))
  fits & !grepl(STRING_ORF_NAME, x)
}

# How many times the identifier map is asked for one set of inputs.
STRING_MAP_ROUNDS <- 3L

# How many names one sentence of `detail` lists.
STRING_DETAIL_MAX <- 10L

# Names joined for `detail`: the first ten, then how many more there are.
string_name_list <- function(x) {
  more <- length(x) - STRING_DETAIL_MAX
  if (more <= 0) {
    return(paste(x, collapse = ", "))
  }
  paste0(
    paste(x[seq_len(STRING_DETAIL_MAX)], collapse = ", "),
    " and ",
    more,
    " more"
  )
}

# The identifier map for `syms`, asked again for the names it leaves out.
#
# get_string_ids sends one row per protein. When two queried names match the
# same protein it keeps the last of them, and the other name has no row. A
# name with no row is asked for again without the name that hid it. The map
# is asked at most STRING_MAP_ROUNDS times, so many names of one protein
# cannot cost a request each. A name STRING does not know has no row in any
# round. A list where every name has a row costs one request.
#
# Returns `map`, the rows read; `unchecked`, the names with no answer,
# because a request failed or the rounds ran out; and `failed`, the envelope
# of the request that failed, or NULL. The rows read before a failure are
# kept. A 404 is STRING's answer for a list with no known name, and a reply
# with no row for the names asked says the same, so neither leaves a name
# unchecked.
string_map_all <- function(syms, species, ...) {
  map <- string_parse_ids(NULL)
  left <- syms
  for (attempt in seq_len(STRING_MAP_ROUNDS)) {
    res <- string_map_ids(left, species, ...)
    if (identical(res$status, "no_data")) {
      return(list(map = map, unchecked = character(), failed = NULL))
    }
    if (!isTRUE(res$ok)) {
      return(list(map = map, unchecked = left, failed = res))
    }
    added <- res$data[res$data$query %in% left, , drop = FALSE]
    if (nrow(added) == 0) {
      return(list(map = map, unchecked = character(), failed = NULL))
    }
    map <- rbind(map, added)
    left <- setdiff(left, c(map$query, map$preferred))
    if (length(left) == 0) {
      break
    }
  }
  list(map = map, unchecked = left, failed = NULL)
}

# What STRING did with each input, read from the identifier map.
#
# `other` holds the map rows whose protein has another name than the input.
# `switched` holds the rows of `other` whose input is a name and not an
# identifier: STRING has no protein with that name and used its closest
# match, which can be an older or newer symbol of the same gene (GBA1 gives
# GBA) or another gene (TERC, an RNA gene, gives the protein GAR1). The map
# does not say which. `unknown` holds the inputs with no match, and
# `unchecked` the inputs the map gave no answer for.
string_sort_inputs <- function(syms, checked) {
  map <- checked$map
  other <- map[!string_same_name(map$query, map$preferred), , drop = FALSE]
  list(
    other = other,
    switched = other[!string_is_identifier(other$query), , drop = FALSE],
    unknown = setdiff(syms, c(map$query, map$preferred, checked$unchecked)),
    unchecked = checked$unchecked,
    failed = checked$failed
  )
}

# The sentences for `detail`: the inputs STRING matched to a protein with
# another name, the inputs it has no match for, and the inputs the identifier
# map gave no answer for. NULL when there are none.
string_network_detail <- function(sorted, strict) {
  parts <- character()
  if (nrow(sorted$switched) > 0) {
    pairs <- string_name_list(paste0(
      sorted$switched$query,
      " (",
      sorted$switched$preferred,
      ")"
    ))
    parts <- if (isTRUE(strict)) {
      paste0(
        "Left out, because STRING has no protein with these names and ",
        "matched each to the protein in brackets: ",
        pairs,
        "."
      )
    } else {
      paste0(
        "STRING has no protein with these names and matched each to the ",
        "protein in brackets: ",
        pairs,
        ". The table holds the edges of those proteins."
      )
    }
  }
  if (length(sorted$unknown) > 0) {
    parts <- c(
      parts,
      paste0("No match in STRING: ", string_name_list(sorted$unknown), ".")
    )
  }
  if (length(sorted$unchecked) > 0) {
    reason <- if (is.null(sorted$failed)) {
      paste0(
        "STRING's identifier map left these inputs out of ",
        STRING_MAP_ROUNDS,
        " replies"
      )
    } else {
      paste0(
        "A request for STRING's identifier map failed (",
        sorted$failed$status,
        ")"
      )
    }
    parts <- c(
      parts,
      paste0(
        reason,
        ", so these inputs could not be checked and their edges carry ",
        "STRING's names: ",
        string_name_list(sorted$unchecked),
        "."
      )
    )
  }
  if (length(parts) == 0) NULL else paste(parts, collapse = " ")
}

#' Interaction partners for one gene
#'
#' @section A name STRING does not hold:
#' STRING answers a name it does not hold with its closest match. That is
#' often an older or newer symbol of the same gene (`GBA1` gives GBA), and it
#' can be another gene: `TERC`, an RNA gene, gives the partners of the protein
#' GAR1. STRING's reply does not say which case it is. The `matched` column
#' holds STRING's name for the protein the partners belong to, and `detail`
#' says so when that name differs from `symbol` without case. With
#' `strict = TRUE` such a name gives `no_data`, and `detail` names the protein
#' STRING offered.
#'
#' An identifier is resolved to its protein and is never noted or refused: a
#' STRING id, an Ensembl id, or a UniProt accession such as `"P04637"`. A
#' gene name shaped like a UniProt accession, such as `B3GNT1`, is read as
#' one, and `matched` shows the protein STRING used. A name of the form
#' `C6orf8` is always read as a name.
#'
#' @section On STRING's content type:
#' STRING serves JSON as `text/json`, not `application/json`. A client that
#' trusts the content-type header rejects a valid body. `biohttp` parses with
#' `check_type = FALSE`, so STRING's responses are read.
#'
#' @param symbol A gene symbol, or an identifier STRING resolves, such as a
#'   UniProt accession.
#' @param species An NCBI taxon id. Defaults to human.
#' @param limit How many partners to return. STRING sends the top `limit`
#'   partners by score and gives no total, so a table of `limit` rows can be
#'   a part of what STRING holds.
#' @param strict Whether to refuse a name STRING matched to a protein with
#'   another name. `FALSE` returns that protein's partners and says so in
#'   `detail`. `strict` is for gene symbols: a RefSeq id, an Entrez id or a
#'   locus name of another species is treated as a name STRING does not hold.
#' @param ... Passed to [biohttp::get_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [string_parse_partners()].
#'
#' @references
#' Szklarczyk et al. (2023). The STRING database in 2023: protein-protein
#' association networks and functional enrichment analyses for any sequenced
#' genome of interest. Nucleic Acids Research 51(D1), D638-D646.
#' \doi{10.1093/nar/gkac1000}
#'
#' Service documentation: <https://string-db.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(string_partners("TP53"))
#' }
#'
#' @export
string_partners <- function(
  symbol,
  species = STRING_HUMAN,
  limit = 25,
  strict = FALSE,
  ...
) {
  cleaned <- clean_symbol(symbol)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "STRING",
      detail = "no usable gene symbol was supplied"
    ))
  }
  res <- biohttp::get_json(
    STRING_URL,
    path = "json/interaction_partners",
    query = list(identifiers = cleaned, species = species, limit = limit),
    source = "STRING",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  parsed <- string_parse_partners(res$data)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "STRING",
      http = res$http,
      detail = paste0("STRING found no partners for ", cleaned)
    ))
  }
  matched <- parsed$matched[1]
  switched <- !is.na(matched) &&
    !string_same_name(cleaned, matched) &&
    !string_is_identifier(cleaned)
  detail <- NULL
  if (switched && isTRUE(strict)) {
    return(biohttp::status_no_data(
      source = "STRING",
      http = res$http,
      detail = paste0(
        "STRING has no protein named ",
        cleaned,
        ". It matched the name to ",
        matched,
        ", which can be another gene, so the partners of ",
        matched,
        " are not returned. Call string_partners(\"",
        matched,
        "\") if that is the gene meant."
      )
    ))
  }
  if (switched) {
    detail <- paste0(
      "STRING has no protein named ",
      cleaned,
      ". It matched the input to ",
      matched,
      ", and the rows are the partners of ",
      matched,
      "."
    )
  }
  biohttp::envelope(
    "ok",
    data = parsed,
    source = "STRING",
    http = res$http,
    detail = detail
  )
}

#' The STRING identifier map for a set of symbols
#'
#' Maps each queried symbol to STRING's own `preferredName`. Needed to interpret
#' network edges; see [string_reconcile_edges()].
#'
#' STRING maps a name it does not hold to its closest match, which can be
#' another gene: `TERC`, an RNA gene, maps to the protein GAR1. A row whose
#' `preferred` differs from `query` is a match of that kind, an older or
#' newer symbol of the same gene, or an identifier, and the map does not say
#' which. The map has one row per protein, so when two symbols match the same
#' protein only the last of them has a row. A symbol STRING does not know has
#' no row.
#'
#' @param symbols Gene symbols.
#' @inheritParams string_partners
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [string_parse_ids()].
#'
#' @inherit string_partners references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(string_map_ids(c("SEPTIN9", "TP53")))
#' }
#'
#' @export
string_map_ids <- function(symbols, species = STRING_HUMAN, ...) {
  syms <- string_symbols(symbols)
  if (length(syms) == 0) {
    return(biohttp::status_no_data(
      source = "STRING",
      detail = "no usable gene symbols were supplied"
    ))
  }
  res <- biohttp::get_json(
    STRING_URL,
    path = "json/get_string_ids",
    query = list(
      identifiers = paste(syms, collapse = "\r"),
      species = species,
      limit = 1
    ),
    source = "STRING",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  biohttp::status_ok(
    data = string_parse_ids(res$data),
    source = "STRING",
    http = res$http
  )
}

#' The interaction network within a set of genes
#'
#' Returns the high-confidence edges among the given genes, with the endpoints
#' reconciled back to the queried symbols.
#'
#' @section Knowing what was asked:
#' The result carries `queried`, the symbol set sent to STRING after the
#' 500-identifier cap, plus `truncated` and `n_dropped`. With them a caller can
#' tell a gene measured to have no partners from a gene that was never sent.
#' Reporting the second as the first would invent a negative result.
#'
#' @section Names STRING does not hold:
#' STRING builds the network from its closest match for each input. For a
#' name it does not hold, that is often an older or newer symbol of the same
#' gene (`GBA1` gives GBA), and it can be another gene: `TERC`, an RNA gene,
#' is matched to the protein GAR1. The identifier map does not say which case
#' it is.
#'
#' With `reconcile = TRUE` the edges of such a protein are renamed to the
#' queried name, and `detail` names the input with STRING's name in brackets,
#' as in `TERC (GAR1)`. A STRING name that is itself one of the inputs is
#' never renamed: for `GAR1`, `TERC` and `DKC1` the edges of GAR1 stay GAR1.
#' `detail` also names every input STRING has no match for. An identifier,
#' such as a UniProt accession or an Ensembl id, is renamed to the input and
#' is not noted. A gene name shaped like a UniProt accession, such as
#' `B3GNT1`, is read as one; the `matched` column of [string_partners()]
#' shows the protein STRING used for it. A name of the form `C6orf8` is
#' always read as a name.
#'
#' With `strict = TRUE` an input STRING matched to a protein with another
#' name is left out. It is not in `queried`, the edges of its protein are
#' dropped unless that protein was itself queried, and `detail` names it.
#' Identifiers are kept. If a request for the identifier map fails, the call
#' fails with that request's envelope.
#'
#' @section Inputs that could not be checked:
#' STRING's identifier map holds one row per protein, so an input that shares
#' its protein with another input is asked for again, up to three requests
#' in all. An input still left out then, or left out because a later request
#' failed, is named in `detail` as not checked. The rows already read are
#' used, and the edges of an input that was not checked carry STRING's
#' names. Each list in `detail` names ten inputs and then says how many more
#' there are.
#'
#' @param symbols Gene symbols. At least two, since one gene has no network.
#' @param required_score STRING's 0-1000 combined-score threshold.
#' @param reconcile Whether to fetch the identifier map, translate edge
#'   endpoints back into your symbols, and name in `detail` the inputs STRING
#'   matched to another name or not at all. Costs one extra request, and up
#'   to two more when the map leaves inputs out.
#' @param strict Whether to leave out an input STRING matched to a protein
#'   with another name. Reads the identifier map also when `reconcile` is
#'   `FALSE`. `strict` is for gene symbols: a RefSeq id, an Entrez id or a
#'   locus name of another species is treated as a name STRING does not hold.
#' @inheritParams string_partners
#'
#' @return A biohttp envelope whose `data` is a list of `edges` (see
#'   [string_parse_network()]), `queried`, `n_query`, `truncated`, and
#'   `n_dropped`.
#'
#' @inherit string_partners references
#'
#' @examples
#' \donttest{
#' res <- string_network(c("TP53", "NF1", "EGFR"))
#' biohttp::body_or_null(res)$edges
#' }
#'
#' @export
string_network <- function(
  symbols,
  species = STRING_HUMAN,
  required_score = STRING_MIN_SCORE,
  reconcile = TRUE,
  strict = FALSE,
  ...
) {
  syms <- string_symbols(symbols)
  if (length(syms) < 2) {
    return(biohttp::status_no_data(
      source = "STRING",
      detail = "a network needs at least two usable gene symbols"
    ))
  }
  n_all <- length(syms)
  truncated <- n_all > STRING_MAX_NODES
  if (truncated) {
    syms <- syms[seq_len(STRING_MAX_NODES)]
  }
  res <- biohttp::get_json(
    STRING_URL,
    path = "json/network",
    query = list(
      identifiers = paste(syms, collapse = "\r"),
      species = species,
      required_score = required_score
    ),
    source = "STRING",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  edges <- string_parse_network(res$data)
  queried <- syms
  detail <- NULL
  # The map is read even when there are no edges. An input STRING has no
  # match for would otherwise read as a gene with no partners in the set.
  if (isTRUE(reconcile) || isTRUE(strict)) {
    checked <- string_map_all(syms, species, ...)
    # A strict result needs every request of the map. An input left unread
    # could be the identifier that keeps a protein's edges.
    if (isTRUE(strict) && !is.null(checked$failed)) {
      return(checked$failed)
    }
    # After a failed request the rows read so far are used.
    sorted <- string_sort_inputs(syms, checked)
    rename <- sorted$other
    if (isTRUE(strict)) {
      # The proteins that only a switched input brought in.
      kept <- !(checked$map$query %in% sorted$switched$query)
      gone <- setdiff(
        sorted$switched$preferred,
        c(checked$map$preferred[kept], syms)
      )
      edges <- edges[
        !(edges$gene_a %in% gone | edges$gene_b %in% gone),
        ,
        drop = FALSE
      ]
      queried <- setdiff(syms, sorted$switched$query)
      rename <- rename[!(rename$query %in% sorted$switched$query), ]
    }
    if (isTRUE(reconcile)) {
      # A STRING name that is itself an input keeps its edges.
      edges <- string_reconcile_edges(
        edges,
        rename[!(rename$preferred %in% syms), , drop = FALSE]
      )
    }
    detail <- string_network_detail(sorted, strict)
  }
  biohttp::envelope(
    "ok",
    data = list(
      edges = edges,
      queried = queried,
      n_query = length(queried),
      truncated = truncated,
      n_dropped = if (truncated) n_all - STRING_MAX_NODES else 0L
    ),
    source = "STRING",
    http = res$http,
    detail = detail
  )
}
