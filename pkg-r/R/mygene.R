# MyGene.info: gene identity and annotation.
#
# Endpoint: https://mygene.info/v3

MYGENE_BASE <- "https://mygene.info/v3"

# The fields fetched by both the single and the batch path, kept in one place so
# the two cannot drift.
#
# HGNC is upper case. Every other field here is lower case, but MyGene names
# this one `HGNC` in both the request and the response, so asking for `hgnc`
# returns nothing and reads as "this gene has no HGNC id". Monarch's gene
# endpoints are keyed on this id, and nothing else in this table can stand in
# for it.
MYGENE_FIELDS <- paste(
  "name",
  "symbol",
  "entrezgene",
  "ensembl.gene",
  "uniprot",
  "HGNC",
  "type_of_gene",
  "summary",
  # Read only to pick the reference Ensembl id. See mygene_ensembl_gene().
  "genomic_pos.chr",
  "genomic_pos.ensemblgene",
  sep = ","
)

# The fields the batch POST matches each query against, so mixed identifier
# types resolve in one request without a per-token prefix. mygene_gene() sends
# a symbol through the same POST with the same scopes, so one gene and a list
# of genes resolve alike.
#
# A GET to `/query` cannot stand in for it, because it has no `scopes` and
# scores a match another way. The `symbol` scope of the POST finds GBA1 for
# GBA, a symbol the gene had before, with a score near 101. An alias that
# several genes share scores near 21. A GET for `symbol:GBA OR alias:GBA`
# finds GBA1 through `alias` alone, with the score of any other alias.
MYGENE_BATCH_SCOPES <- "symbol,alias,ensembl.gene,entrezgene,retired"

# The documented ceiling on identifiers per batch POST. MyGene answers a
# larger body with an error instead of truncating it, so a gene list longer
# than this has to be chunked and the chunks merged back in input order.
MYGENE_BATCH <- 1000L

# Build the query term of a GET, detecting Ensembl gene and Entrez ids so they
# resolve on their own field. A versioned Ensembl id (ENSG00000141510.17)
# loses its version first: MyGene indexes the bare id and finds nothing for
# the other. Anything else comes back unchanged, and mygene_gene() sends it as
# a symbol through the batch POST. Sent as the `q` of a GET it would be a
# search of every field, where "GBA" finds LOC106627981 and "insulin" finds
# INS.
mygene_query_term <- function(symbol) {
  symbol <- strip_gene_version(symbol)
  if (grepl("^ENSG\\d+", symbol, ignore.case = TRUE)) {
    paste0("ensembl.gene:", symbol)
  } else if (grepl("^\\d+$", symbol)) {
    paste0("entrezgene:", symbol)
  } else {
    symbol
  }
}

# The shape of a UniProt accession, such as P04637 or A0A024R1R8.
MYGENE_UNIPROT_SHAPE <- paste0(
  "^([OPQ][0-9][A-Z0-9]{3}[0-9]|",
  "[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)

# The query term of a GET for a protein or transcript id, or NULL when the
# identifier is shaped like none of them. The batch scopes hold no such id, so
# the POST answers `notfound` for P04637, NM_000546 and ENST00000269305, and
# each has a field of its own:
#
# - `uniprot` for a UniProt accession, Swiss-Prot or TrEMBL.
# - `refseq` for a RefSeq transcript or protein id (NM_, NR_, NP_, XM_, XR_,
#   XP_). MyGene finds it with no version, and with the current version only:
#   NM_000546 and NM_000546.6 find TP53, and NM_000546.5 finds nothing. Older
#   versions are common in variant files and HGVS names, so the version is
#   dropped.
# - `ensembl.transcript` and `ensembl.protein` for an ENST or ENSP id. MyGene
#   indexes these with no version and finds nothing for ENST00000269305.9, so
#   the version is dropped here too.
#
# A gene symbol can fit the UniProt shape, as P2RY12 does. mygene_gene() asks
# for the identifier as a symbol first for that reason, and uses this term
# only when no gene has it as a symbol or an alias.
mygene_accession_term <- function(id) {
  bare <- sub("\\.[0-9]+$", "", id)
  if (grepl("^ENS[TP][0-9]+(\\.[0-9]+)?$", id, ignore.case = TRUE)) {
    field <- if (grepl("^ENST", id, ignore.case = TRUE)) {
      "ensembl.transcript"
    } else {
      "ensembl.protein"
    }
    return(paste0(field, ":", bare))
  }
  if (grepl("^[NX][MRP]_[0-9]+(\\.[0-9]+)?$", id, ignore.case = TRUE)) {
    return(paste0("refseq:", bare))
  }
  if (grepl(MYGENE_UNIPROT_SHAPE, id, ignore.case = TRUE)) {
    return(paste0("uniprot:", id))
  }
  NULL
}

# A MyGene field can be a scalar or a list of several mappings. Take the first.
mygene_first <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return(NA_character_)
  }
  if (is.list(x)) {
    x <- unlist(x, use.names = FALSE)
  }
  if (length(x) == 0) NA_character_ else as.character(x[[1]])
}

# How many different values a MyGene field holds: 0 when it is absent.
mygene_count <- function(x) {
  x <- as.character(unlist(x, use.names = FALSE))
  length(unique(x[!is.na(x) & nzchar(x)]))
}

# Two scores closer than this share of the best one count as equal, so a
# rounding difference between two tied hits does not make one look best. A
# better kind of match is several times the score of a weaker one: see the
# note on MYGENE_BATCH_SCOPES.
MYGENE_SCORE_TIE <- 1e-3

# The symbols of the hits that tie for the best score, sorted, when no hit has
# the token as its official symbol. An empty vector when the hits name one
# gene: an official symbol, a single hit, or one hit that outscores the rest.
#
# An alias can belong to several genes. "PD1" is an alias of PDCD1, SNCA and
# SPATA2, MyGene gives the three the same score, and their order changes from
# one request to the next. No hit is better than the others, so none is
# picked. Hits with no `_score` cannot be compared and are left to
# mygene_pick_hit().
mygene_tied_symbols <- function(hits, token) {
  if (is.null(hits) || length(hits) < 2) {
    return(character())
  }
  symbol <- col_chr(hits, "symbol")
  if (any(toupper(symbol) %in% toupper(token[!is.na(token)]))) {
    return(character())
  }
  score <- suppressWarnings(col_num(hits, "_score"))
  if (anyNA(score)) {
    return(character())
  }
  best <- max(score)
  tied <- unique(symbol[score >= best - abs(best) * MYGENE_SCORE_TIE])
  tied <- tied[!is.na(tied) & nzchar(tied)]
  if (length(tied) < 2) character() else sort(tied)
}

# The `detail` for the tokens that mygene_tied_symbols() could not settle.
# `tied` is a list of candidate symbols, named by token.
mygene_tie_note <- function(tied) {
  listed <- vapply(
    names(tied),
    function(token) {
      paste0(token, " (", paste(tied[[token]], collapse = ", "), ")")
    },
    character(1)
  )
  paste0(
    "MyGene scores several genes the same for an alias, so no gene was ",
    "picked: ",
    paste(listed, collapse = "; "),
    ". Ask for a gene by its symbol."
  )
}

# Chromosomes of the reference assembly, in the order a tie is broken. A gene
# in the region X and Y share has one id on each, and X comes first.
MYGENE_REFERENCE_CHROMOSOMES <- c(as.character(1:22), "X", "Y", "MT")

# The reference Ensembl id of a gene, or NA.
#
# MyGene sends `ensembl` as one object for most genes, and as a list of objects
# when a gene has more than one Ensembl id, as PTEN and MUC16 do. The extra ids
# sit on assembly patches or alternate haplotypes. Reading `ensembl.gene` off a
# list gives nothing.
#
# The list is not ordered reference first either. For HLA-A the id on
# chromosome 6 is the last. The first is on an alternate haplotype: it looks
# like a normal id, and Open Targets and the Human Protein Atlas find nothing
# for it, since both use reference ids.
#
# `ensembl` does not say where an id sits, so `genomic_pos` is fetched too. Each
# of its entries pairs a chromosome with the id placed there. With several ids,
# the one on a reference chromosome is kept. A gene with several ids and none
# on a reference chromosome, such as HLA-DRB3, gets NA. A gene with one id keeps
# it, wherever it sits.
mygene_ensembl_gene <- function(hit) {
  ensembl <- biohttp::pluck_at(hit, "ensembl")
  if (is.null(ensembl) || length(ensembl) == 0) {
    return(NA_character_)
  }
  # One object has names. A list of objects does not.
  entries <- if (is.null(names(ensembl))) ensembl else list(ensembl)
  ids <- unlist(
    lapply(entries, function(entry) biohttp::pluck_at(entry, "gene")),
    use.names = FALSE
  )
  ids <- unique(as.character(ids))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if (length(ids) <= 1) {
    return(if (length(ids) == 1) ids else NA_character_)
  }

  positions <- biohttp::pluck_at(hit, "genomic_pos")
  if (!is.null(names(positions))) {
    positions <- list(positions)
  }
  pos_id <- vapply(
    positions,
    function(pos) mygene_first(biohttp::pluck_at(pos, "ensemblgene")),
    character(1)
  )
  pos_chr <- vapply(
    positions,
    function(pos) mygene_first(biohttp::pluck_at(pos, "chr")),
    character(1)
  )
  keep <- pos_id %in% ids & pos_chr %in% MYGENE_REFERENCE_CHROMOSOMES
  if (!any(keep)) {
    return(NA_character_)
  }
  pos_id <- pos_id[keep]
  pos_chr <- pos_chr[keep]
  pos_id[[order(match(pos_chr, MYGENE_REFERENCE_CHROMOSOMES))[[1]]]]
}

#' Choose the best MyGene hit for a queried token
#'
#' MyGene's `_score` can rank a fuzzy alias or retired match to a different
#' gene above the exact symbol match. Querying `"TTN"` with the alias and
#' retired scopes returns TTR (entrez 7276) ahead of TTN (7273). Taking the
#' top-scored hit therefore returns the wrong gene, silently.
#'
#' So a hit whose official symbol equals the token wins, case-insensitively.
#' Only when none does, as for an alias such as `"p53"`, does MyGene's own
#' best-scored hit get used.
#'
#' An alias can belong to several genes. `"PD1"` is an alias of PDCD1, SNCA and
#' SPATA2, and MyGene gives the three the same `_score`, in an order that
#' changes between requests. When no hit has the token as its symbol and two or
#' more hits share the best score, no hit is picked and the result is `NULL`.
#' Hits with no `_score` cannot be compared, and the first one is used.
#'
#' It is exported so a caller assembling its own hits can apply the same rule.
#'
#' @param hits A list of hit records from a MyGene response.
#' @param token The identifier that was queried.
#'
#' @return One hit record. `NULL` when `hits` is empty, or when several hits
#'   tie for the best score and none has `token` as its symbol.
#'
#' @inherit mygene_gene references
#'
#' @examples
#' hits <- list(
#'   list(symbol = "TTR", entrezgene = "7276"),
#'   list(symbol = "TTN", entrezgene = "7273")
#' )
#' mygene_pick_hit(hits, "TTN")$entrezgene
#'
#' @export
mygene_pick_hit <- function(hits, token) {
  if (is.null(hits) || length(hits) == 0) {
    return(NULL)
  }
  for (hit in hits) {
    symbol <- biohttp::pluck_at(hit, "symbol", default = "")
    if (nzchar(symbol) && identical(toupper(symbol), toupper(token))) {
      return(hit)
    }
  }
  if (length(mygene_tied_symbols(hits, token)) > 0) {
    return(NULL)
  }
  hits[[1]]
}

#' Turn MyGene hits into a gene table
#'
#' Needs no network. Takes an already-parsed response body.
#'
#' @param body A parsed MyGene `/query` response, the whole body including
#'   `hits`.
#' @param symbol The identifier that was queried, used to break the scoring tie
#'   described in [mygene_pick_hit()] and as the fallback symbol.
#'
#' @return A one-row tibble with `symbol`, `name`, `summary`, `entrez`,
#'   `ensembl_gene`, `uniprot`, `hgnc`, `type_of_gene`, and `n_uniprot`. `NULL`
#'   when the body carries no usable hit, or when several hits tie as described
#'   in [mygene_pick_hit()]. `n_uniprot` is the number of Swiss-Prot accessions
#'   MyGene lists for the gene, and `uniprot` is the first of them. GNAS has
#'   four. The order MyGene lists them in carries no meaning, so with
#'   `n_uniprot` above 1 the first is one of several and no better than the
#'   others. When a gene has several Ensembl ids, `ensembl_gene`
#'   is the one on a reference chromosome (1 to 22, X, Y or MT), and `NA` when
#'   none of them is. Picking it needs `genomic_pos` in the body, which
#'   [mygene_gene()] and [mygene_genes()] ask for. A body fetched without it
#'   gives `NA` for any gene with several ids.
#'
#' @inherit mygene_gene references
#'
#' @examples
#' body <- list(hits = list(list(
#'   symbol = "TP53",
#'   name = "tumor protein p53",
#'   entrezgene = "7157"
#' )))
#' mygene_parse_hits(body, "TP53")
#'
#' @export
mygene_parse_hits <- function(body, symbol = NA_character_) {
  hits <- biohttp::pluck_at(body, "hits")
  hit <- mygene_pick_hit(hits, symbol)
  mygene_row(hit, symbol)
}

# One hit record to one tibble row. NULL for a missing or explicitly notfound
# hit, so a caller never has to tell "no gene" from "wrong gene".
mygene_row <- function(hit, fallback_symbol = NA_character_) {
  if (is.null(hit)) {
    return(NULL)
  }
  if (isTRUE(biohttp::pluck_at(hit, "notfound", default = FALSE))) {
    return(NULL)
  }
  tibble::tibble(
    symbol = as.character(
      biohttp::pluck_at(hit, "symbol", default = fallback_symbol)
    ),
    name = chr_at(hit, "name"),
    summary = chr_at(hit, "summary"),
    entrez = as.character(
      biohttp::pluck_at(hit, "entrezgene", default = NA_character_)
    ),
    ensembl_gene = mygene_ensembl_gene(hit),
    uniprot = mygene_first(
      biohttp::pluck_at(hit, "uniprot", "Swiss-Prot")
    ),
    # Bare digits, the way MyGene sends it. Monarch wants the CURIE form, which
    # monarch_hgnc_id() builds; keeping the raw value here means this column
    # does not bake in one consumer's formatting.
    hgnc = chr_at(hit, "HGNC"),
    type_of_gene = chr_at(hit, "type_of_gene"),
    n_uniprot = mygene_count(biohttp::pluck_at(hit, "uniprot", "Swiss-Prot"))
  )
}

#' Turn a MyGene batch response into a gene table
#'
#' Needs no network. The batch `/query` POST returns a flat array where each
#' element echoes its input `query`. An ambiguous query yields several elements,
#' best `_score` first, and an unmatched one yields an element with `notfound =
#' true`.
#'
#' Hits are grouped by the echoed query and resolved through [mygene_pick_hit()],
#' then mapped back onto `symbols` in input order, so a caller zips the
#' result onto its input by position. An unmatched or invalid token yields a row
#' of `NA` instead of being dropped, because a shorter table would silently
#' shift every row after it. An alias that several genes share with the same
#' score yields a row of `NA` too, since [mygene_pick_hit()] picks none of
#' them.
#'
#' A versioned Ensembl id in `symbols`, such as `"ENSG00000141510.17"`, is
#' matched against the hits for the bare id, which is what [mygene_genes()]
#' sends. An unmatched row still carries the id as the caller wrote it.
#'
#' @param body A parsed MyGene batch response, a flat list of hit records.
#' @param symbols The identifiers that were queried, in the order asked.
#'
#' @return A tibble with one row per entry in `symbols`, same order, with the
#'   columns of [mygene_parse_hits()]. The note there on `ensembl_gene` and
#'   `genomic_pos` applies here too.
#'
#' @inherit mygene_gene references
#'
#' @examples
#' body <- list(
#'   list(query = "TP53", symbol = "TP53", entrezgene = "7157"),
#'   list(query = "NOPE", notfound = TRUE)
#' )
#' mygene_parse_batch(body, c("TP53", "NOPE"))
#'
#' @export
mygene_parse_batch <- function(body, symbols) {
  by_query <- mygene_group_hits(body)
  rows <- lapply(symbols, function(symbol) {
    cleaned <- clean_symbol(symbol)
    if (is.null(cleaned)) {
      return(mygene_empty_row(as.character(symbol)))
    }
    # Hits echo the id that was sent, which has no version. The row keeps the
    # caller's own id.
    key <- strip_gene_version(cleaned)
    row <- mygene_row(mygene_pick_hit(by_query[[key]], key), cleaned)
    row %||% mygene_empty_row(cleaned)
  })
  do.call(rbind, rows)
}

# The hits of a batch response, grouped by the query each one echoes. Every
# hit for a query is kept, in MyGene's best-score-first order, so
# mygene_pick_hit() can override the score with an exact symbol match.
mygene_group_hits <- function(body) {
  by_query <- list()
  # A body that is no list holds no hit, and neither does an element that is
  # no record, such as the `success` flag of an error object.
  if (!is.list(body)) {
    return(by_query)
  }
  for (hit in body) {
    if (!is.list(hit)) {
      next
    }
    query <- biohttp::pluck_at(hit, "query")
    if (biohttp::is_blank(query)) {
      next
    }
    by_query[[query]] <- c(by_query[[query]], list(hit))
  }
  by_query
}

# The body of a batch POST for one chunk of identifiers.
#
# `species` goes out as text. MyGene takes a name or a taxonomy id, and a
# taxonomy id given as a number would be a JSON number in the body. MyGene
# answers that with HTTP 400 and a message that it takes `species` as a string
# only. A GET has no such trouble, since a query string holds text only.
mygene_batch_body <- function(queries, species) {
  if (is.numeric(species)) {
    species <- format(species, scientific = FALSE, trim = TRUE)
  }
  list(
    q = as.list(queries),
    scopes = MYGENE_BATCH_SCOPES,
    fields = MYGENE_FIELDS,
    species = as.character(species)
  )
}

# Look one identifier up on a field of its own with a GET, and build the
# envelope. `term` is the fielded query, such as "entrezgene:7157", and
# `label` is the identifier as the caller wrote it.
#
# The first hit is the answer. An id names its gene, so the rule for an alias
# that several genes share, in mygene_pick_hit(), has no place here.
mygene_gene_by_field <- function(term, label, species, ...) {
  res <- biohttp::get_json(
    MYGENE_BASE,
    path = "query",
    query = list(
      q = term,
      species = species,
      size = 5,
      fields = MYGENE_FIELDS
    ),
    source = "MyGene",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  hits <- biohttp::pluck_at(res$data, "hits")
  parsed <- if (length(hits) > 0) mygene_row(hits[[1]], label)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "MyGene",
      http = res$http,
      detail = paste0("no MyGene hit for ", label)
    ))
  }
  biohttp::status_ok(data = parsed, source = "MyGene", http = res$http)
}

# A placeholder row for a token that resolved to nothing. Keeps the output the
# same length as the input.
mygene_empty_row <- function(symbol) {
  tibble::tibble(
    symbol = as.character(symbol),
    name = NA_character_,
    summary = NA_character_,
    entrez = NA_character_,
    ensembl_gene = NA_character_,
    uniprot = NA_character_,
    hgnc = NA_character_,
    type_of_gene = NA_character_,
    n_uniprot = NA_integer_
  )
}

#' Look up one gene
#'
#' A symbol is matched the way [mygene_genes()] matches it: against the
#' official symbol, the aliases and the previous symbols of each gene, and
#' against no other text. `"GBA"` gives GBA1 and `"p53"` gives TP53. A word that
#' is no symbol, alias or identifier, such as `"insulin"`, is `no_data`.
#'
#' @section Identifiers:
#' The function takes these, and each is looked up on its own field:
#'
#' * A gene symbol, an alias or a previous symbol, such as `"TP53"` or `"p53"`.
#' * An Ensembl gene id, such as `"ENSG00000141510"`.
#' * An Entrez gene id, such as `"7157"`.
#' * A UniProt accession, such as `"P04637"`.
#' * A RefSeq transcript or protein id, such as `"NM_000546"` or
#'   `"NP_000537"`.
#' * An Ensembl transcript or protein id, such as `"ENST00000269305"` or
#'   `"ENSP00000269305"`.
#'
#' An Ensembl or RefSeq id can have a version, as in `"ENSG00000141510.17"`
#' or `"NM_000546.5"`, and it is looked up without it. MyGene knows a RefSeq id
#' with its current version only, so `"NM_000546.5"`, a version RefSeq has
#' replaced, would find nothing as written. The gene is the same for every
#' version of an id.
#'
#' An accession or a transcript id is tried as a symbol first, because a symbol
#' can look like one: P2RY12 has the shape of a UniProt accession. The lookup
#' on its own field follows only when no gene has it as a symbol or an alias,
#' so such an identifier takes two requests. When it belongs to several genes,
#' as the histone H4 accession `"P62805"` does, the first gene MyGene lists is
#' returned.
#'
#' @section Shared aliases:
#' An alias can belong to several genes. `"PD1"` is an alias of PDCD1, SNCA and
#' SPATA2, and MyGene scores the three the same. No gene is picked then: the
#' result is `no_data`, and `detail` names the candidates. See
#' [mygene_pick_hit()].
#'
#' @param symbol One identifier of a gene: a symbol or an alias, or one of the
#'   ids listed under Identifiers. More than one value is an error: use
#'   [mygene_genes()] for many.
#' @param species A species name or a taxonomy id, passed through to MyGene:
#'   `"human"` and `9606` mean the same.
#' @param ... Passed to [biohttp::post_json()] for a symbol and to
#'   [biohttp::get_json()] for an id. Both take the same arguments, for
#'   example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a one-row tibble. See
#'   [mygene_parse_hits()] for the columns. The status is `error` when MyGene
#'   answers a symbol lookup with a body that is not a list of hits.
#'
#' @references
#' Xin et al. (2016). High-performance web services for querying gene and
#' variant annotation. Genome Biology 17, 91.
#' \doi{10.1186/s13059-016-0953-9}
#'
#' Service documentation: <https://mygene.info/>
#'
#' @examples
#' \donttest{
#' res <- mygene_gene("TP53")
#' biohttp::body_or_null(res)
#' }
#'
#' @export
mygene_gene <- function(symbol, species = "human", ...) {
  cleaned <- clean_symbol(symbol)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "MyGene",
      detail = "no usable gene identifier was supplied"
    ))
  }
  key <- strip_gene_version(cleaned)
  term <- mygene_query_term(cleaned)
  if (!identical(term, key)) {
    # An Ensembl gene id or an Entrez id.
    return(mygene_gene_by_field(term, cleaned, species, ...))
  }

  # Anything else is asked for as a symbol. It goes through the batch POST,
  # alone, so it is matched on the same fields as a symbol given to
  # mygene_genes().
  res <- biohttp::post_json(
    paste0(MYGENE_BASE, "/query"),
    body = mygene_batch_body(key, species),
    source = "MyGene",
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  hits <- mygene_group_hits(res$data)[[key]]
  if (is.null(hits)) {
    # MyGene answers each query of a POST with a hit or with `notfound`, and
    # both echo the query. A body with neither, such as an object holding
    # `success: false`, says nothing about the gene, so it is no miss.
    return(biohttp::status_error(
      source = "MyGene",
      http = res$http,
      detail = paste0(
        "MyGene sent an unexpected body for ",
        cleaned,
        ": it holds no hit and no `notfound` for the query"
      )
    ))
  }
  tied <- mygene_tied_symbols(hits, key)
  if (length(tied) > 0) {
    return(biohttp::status_no_data(
      source = "MyGene",
      http = res$http,
      detail = mygene_tie_note(structure(list(tied), names = cleaned))
    ))
  }
  parsed <- mygene_row(mygene_pick_hit(hits, key), cleaned)
  if (!is.null(parsed)) {
    return(biohttp::status_ok(
      data = parsed,
      source = "MyGene",
      http = res$http
    ))
  }
  # No gene has it as a symbol or an alias. A protein or transcript id is
  # looked up once more, on its own field.
  term <- mygene_accession_term(cleaned)
  if (!is.null(term)) {
    return(mygene_gene_by_field(term, cleaned, species, ...))
  }
  biohttp::status_no_data(
    source = "MyGene",
    http = res$http,
    detail = paste0("no MyGene hit for ", cleaned)
  )
}

#' Look up many genes in one request
#'
#' This uses MyGene's batch POST, so a list of N identifiers takes one round
#' trip and not N. The round trip is where nearly all the time goes.
#'
#' MyGene takes at most 1000 identifiers per POST, see `MYGENE_BATCH`. A
#' longer list is chunked, the chunks are dispatched through
#' [biohttp::post_json_many()], and the hits are merged back onto `symbols`
#' in input order.
#'
#' @section Failed chunks:
#' A chunk that failed gives a row of `NA` per identifier, and the rest of the
#' call goes on. `status` on those rows carries the failing envelope's status,
#' such as `"rate_limited"`. A gene MyGene does not know is also a row of `NA`,
#' with `status` `"ok"`, so the column is what tells an outage from a miss. A
#' blank identifier is never sent, and its row has `status` `"no_data"`. The
#' first failing envelope comes back only when every chunk failed, so an
#' outage still reads as one.
#'
#' @section Shared aliases:
#' An alias can belong to several genes. `"PD1"` is an alias of PDCD1, SNCA and
#' SPATA2, and MyGene scores the three the same. No gene is picked for such an
#' identifier: its row is `NA` with `status` `"no_data"`, and `candidate_symbols`
#' holds the symbols of the genes it could be, such as
#' `"PDCD1; SNCA; SPATA2"`. Look the right one up by its symbol. The envelope's
#' `detail` names each such identifier with its candidates too. See
#' [mygene_pick_hit()].
#'
#' @param symbols Gene symbols, Ensembl gene ids, or Entrez ids. A versioned
#'   Ensembl id such as `"ENSG00000141510.17"` is sent without its version,
#'   and its row still carries the id as written. A UniProt accession, a
#'   RefSeq id or an Ensembl transcript or protein id is not matched here: use
#'   [mygene_gene()] for one.
#' @inheritParams mygene_gene
#' @param chunk_size Identifiers per request, at most `MYGENE_BATCH`.
#' @param ... Passed to [biohttp::post_json_many()].
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per entry in
#'   `symbols`, in the same order: the columns of [mygene_parse_batch()] plus
#'   `candidate_symbols` and `status`. `candidate_symbols` is `NA`, except on
#'   the row of an
#'   alias that several genes share, where it holds their symbols joined with
#'   `"; "`. `status` is `"ok"` for a row whose chunk was answered, the
#'   failing envelope's status for a row whose chunk failed, and `"no_data"`
#'   for a blank identifier, which is never sent, and for an alias that several
#'   genes share.
#'
#' @inherit mygene_gene references
#'
#' @examples
#' \donttest{
#' res <- mygene_genes(c("TP53", "BRCA1", "EGFR"))
#' biohttp::body_or_null(res)
#' }
#'
#' @export
mygene_genes <- function(
  symbols,
  species = "human",
  chunk_size = MYGENE_BATCH,
  ...
) {
  cleaned <- vapply(
    symbols,
    function(symbol) clean_symbol(symbol) %||% NA_character_,
    character(1),
    USE.NAMES = FALSE
  )
  # These keys are what is sent. mygene_parse_batch() strips the version the
  # same way when it maps the hits back, so each row still lines up with its
  # input.
  keys <- strip_gene_version(cleaned)
  usable <- unique(keys[!is.na(keys)])
  if (length(usable) == 0) {
    return(biohttp::status_no_data(
      source = "MyGene",
      detail = "no usable gene identifiers were supplied"
    ))
  }
  if (chunk_size < 1 || chunk_size > MYGENE_BATCH) {
    stop(
      "chunk_size has to be between 1 and ",
      MYGENE_BATCH,
      ", the MyGene limit per request",
      call. = FALSE
    )
  }
  chunks <- split(usable, ceiling(seq_along(usable) / chunk_size))
  bodies <- lapply(chunks, mygene_batch_body, species = species)
  results <- biohttp::post_json_many(
    paste0(MYGENE_BASE, "/query"),
    bodies = bodies,
    source = "MyGene",
    ...
  )
  answered <- Filter(function(res) isTRUE(res$ok), results)
  if (length(answered) == 0) {
    return(results[[1]])
  }
  # Every answered chunk is a flat array of hits echoing its query, so the
  # arrays concatenate into one and the batch parser maps them back onto the
  # caller's input. A hit from a failed chunk is absent, and its identifier
  # gets the NA row the parser gives any unmatched token.
  hits <- unlist(
    lapply(answered, function(res) res$data),
    recursive = FALSE,
    use.names = FALSE
  )
  out <- mygene_parse_batch(hits, symbols)

  # A failed chunk and a miss both give a row of NA, so `status` says which
  # one a row is. Each row looks up the chunk its identifier went out in. A
  # blank identifier went out in none, so it is "no_data", as in
  # gnomad_constraints().
  chunk_status <- vapply(
    results,
    function(res) {
      if (isTRUE(res$ok)) "ok" else as.character(res$status %||% "error")
    },
    character(1),
    USE.NAMES = FALSE
  )
  row_chunk <- ceiling(match(keys, usable) / chunk_size)
  status <- ifelse(is.na(row_chunk), "no_data", chunk_status[row_chunk])

  # An alias that several genes share has hits and no gene. Its row is
  # "no_data", which sets it off from a miss, and `candidate_symbols` holds the
  # symbols of the genes it could be. `detail` lists them too.
  by_query <- mygene_group_hits(hits)
  tied <- lapply(usable, function(key) {
    mygene_tied_symbols(by_query[[key]], key)
  })
  names(tied) <- usable
  tied <- tied[lengths(tied) > 0]
  is_tied <- keys %in% names(tied)
  out$candidate_symbols <- NA_character_
  out$candidate_symbols[is_tied] <- vapply(
    tied[keys[is_tied]],
    paste,
    character(1),
    collapse = "; ",
    USE.NAMES = FALSE
  )
  status[is_tied] <- "no_data"
  out$status <- status
  biohttp::envelope(
    "ok",
    data = out,
    source = "MyGene",
    http = 200L,
    detail = if (length(tied) > 0) mygene_tie_note(tied)
  )
}
