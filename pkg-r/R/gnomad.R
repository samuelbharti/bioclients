# gnomAD: population frequency and gene constraint.
#
# Gene constraint and variant frequency are separate entry points, since one
# query cannot answer both. Each has a single lookup and a batched one.
#
# Endpoint: https://gnomad.broadinstitute.org/api (GraphQL)

GNOMAD_URL <- "https://gnomad.broadinstitute.org/api"
GNOMAD_DATASET <- "gnomad_r4"

# gnomAD limits each request by query cost, and the cap is 25. A query with 26
# aliases comes back HTTP 400 with "Query is too expensive (26). Maximum
# allowed cost is 25." Each alias costs one, however many fields it selects,
# so the constraint and the variant batches share this chunk size.
#
# The chunk size is 20 to leave headroom under the cap. A batch that sits on
# the cap and starts failing gives an error that reads like rate limiting, and
# the headroom adds only one request per 100 entries. Check the cap against
# the live API before raising this.
GNOMAD_CHUNK <- 20

# The cost cap itself. A chunk_size above it is refused before any request,
# because gnomAD would refuse the whole chunk.
GNOMAD_COST_CAP <- 25L

# The messages gnomAD sends for a lookup that found nothing. Each is an
# answer, not a failed query: gnomAD replies 200, with the field null in
# `data` and the message in `errors`. The text is all there is to go by:
# gnomAD sends no `extensions.code` with an error.
GNOMAD_NOT_FOUND <- c("Variant not found", "Gene not found")

# The shape of a variant id the batched query will send: chromosome, position,
# ref and alt joined by dashes, as gnomad_variant_id() builds it, matched
# without regard to case. The id is pasted into the query text, so anything
# else is never sent.
GNOMAD_VARIANT_ID_PATTERN <- "^[0-9A-Z]+-[0-9]+-[ACGT]+-[ACGT]+$"

# The chromosomes gnomAD's variant query reads an id on, with or without a
# `chr` prefix and in either case. For any other name it answers "Invalid
# variant ID" (seen for 99, 23, 0, XY, W and GL000220.1). A leading zero is
# not dropped: 017-7676154-G-C is "Variant not found", though 17-7676154-G-C
# is there. So an id on any other chromosome is never sent. M and MT have a
# path of their own, see GNOMAD_MITO_CHROMOSOMES.
GNOMAD_CHROMOSOMES <- c(as.character(1:22), "X", "Y")

# The chromosome an id names: its leading run of letters and digits, after
# the spaces around the id and a `chr` prefix are dropped, in upper case.
#
# gnomAD reads a dash, a colon, a space, a tab, a slash, an underscore, a dot
# or a pipe between the parts of an id, and the separators can be mixed:
# "17 7676154 G-C", "chr17 7676154:G:C", "17/7676154-G-C" and
# "17_7676154_G-C" all return 17-7676154-G-C. So the chromosome ends at the
# first character that is no letter and no digit, whichever it is.
gnomad_id_chromosome <- function(ids) {
  bare <- sub("^chr", "", trimws(as.character(ids)), ignore.case = TRUE)
  toupper(sub("[^A-Za-z0-9].*$", "", bare))
}

# TRUE for an id in several parts, which is an id that names a chromosome.
# An id with no separator in it, such as an rsID, names none.
gnomad_id_has_parts <- function(ids) {
  grepl("[^A-Za-z0-9]", trimws(as.character(ids)))
}

# The names of the mitochondrial genome in a variant id, M, MT or chrM in
# either case. The `variant` query answers "Variant not found" for
# M-3243-A-G, a variant gnomAD has: it serves mitochondrial variants through
# a query of its own, `mitochondrial_variant`, with heteroplasmy counts
# (ac_het, ac_hom) in place of the allele counts read here.
GNOMAD_MITO_CHROMOSOMES <- c("M", "MT")

# What a caller is told about a mitochondrial id, which is never sent.
GNOMAD_MITO_NOTE <- paste(
  "gnomAD keeps mitochondrial variants in a separate table",
  "that this client does not read"
)

# The groups gnomAD leaves out when it reports a group maximum frequency:
# the bottlenecked ancestries, whose founder effects inflate the frequency of
# their own variants, and the remaining/other bucket, which is not a group.
# That bucket is `remaining` in gnomad_r4 and `oth` in the gnomad_r2
# datasets, gnomad_r3 and exac.
# The API does not serve grpmax itself, so gnomad_variant_row() derives it
# from the per-group counts and applies the same exclusion.
GNOMAD_GRPMAX_EXCLUDED <- c("ami", "asj", "fin", "mid", "remaining", "oth")

# Display labels for gnomAD's genetic-ancestry group codes. `oth` is the
# code the gnomad_r2 datasets, gnomad_r3 and exac use for the samples
# gnomad_r4 calls `remaining`.
GNOMAD_POP_LABELS <- c(
  afr = "African / African-American",
  ami = "Amish",
  amr = "Admixed American",
  asj = "Ashkenazi Jewish",
  eas = "East Asian",
  fin = "European (Finnish)",
  mid = "Middle Eastern",
  nfe = "European (non-Finnish)",
  sas = "South Asian",
  remaining = "Remaining",
  oth = "Other"
)

# --- Gene constraint ---------------------------------------------------------

#' Turn a gnomAD constraint response into a table
#'
#' Needs no network. Takes an already-parsed response body.
#'
#' `loeuf` is gnomAD's `oe_lof_upper`. The API calls the field `oe_lof_upper`,
#' and most other places call the same number LOEUF. Both names appear here so
#' a reader who knows either can find it.
#'
#' @param body A parsed gnomAD GraphQL response body.
#' @param symbol The gene symbol that was queried.
#'
#' @return A one-row tibble with `symbol`, `pli`, `loeuf`, `oe_lof`, `oe_mis`,
#'   `mis_z`, `syn_z`, and `lof_z`. `NULL` when the gene has no constraint
#'   block, which is common.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' body <- list(data = list(gene = list(
#'   gnomad_constraint = list(pli = 1, oe_lof_upper = 0.23)
#' )))
#' gnomad_parse_constraint(body, "BRAF")
#'
#' @export
gnomad_parse_constraint <- function(body, symbol = NA_character_) {
  constraint <- biohttp::pluck_at(body, "data", "gene", "gnomad_constraint")
  gnomad_constraint_row(constraint, symbol)
}

# One constraint block to one tibble row.
gnomad_constraint_row <- function(constraint, symbol) {
  if (is.null(constraint)) {
    return(NULL)
  }
  tibble::tibble(
    symbol = as.character(symbol),
    pli = num_at(constraint, "pli"),
    loeuf = num_at(constraint, "oe_lof_upper"),
    oe_lof = num_at(constraint, "oe_lof"),
    oe_mis = num_at(constraint, "oe_mis"),
    mis_z = num_at(constraint, "mis_z"),
    syn_z = num_at(constraint, "syn_z"),
    lof_z = num_at(constraint, "lof_z")
  )
}

#' Gene constraint for one gene
#'
#' How intolerant a gene is to variation. `pli` and `loeuf` summarize
#' loss-of-function intolerance; the Z-scores summarize missense and synonymous
#' depletion.
#'
#' @param symbol A gene symbol.
#' @param reference_genome `"GRCh38"` or `"GRCh37"`.
#' @param ... Passed to [biohttp::post_json()], for example `throttle`.
#'
#' @return A biohttp envelope whose `data` is a one-row tibble. See
#'   [gnomad_parse_constraint()]. `no_data` when gnomAD has no gene by that
#'   symbol, or has the gene but no constraint for it. Any other error from
#'   gnomAD is an `error` envelope.
#'
#' @references
#' Chen et al. (2024). A genomic mutational constraint map using variation
#' in 76,156 human genomes. Nature 625(7993), 92-100.
#' \doi{10.1038/s41586-023-06045-0}
#'
#' Service documentation: <https://gnomad.broadinstitute.org/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(gnomad_constraint("BRAF"))
#' }
#'
#' @export
gnomad_constraint <- function(
  symbol,
  reference_genome = "GRCh38",
  ...
) {
  cleaned <- clean_symbol(symbol)
  if (is.null(cleaned)) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      detail = "no usable gene symbol was supplied"
    ))
  }
  query <- sprintf(
    paste(
      "query($sym: String!) {",
      "  gene(gene_symbol: $sym, reference_genome: %s) {",
      "    gnomad_constraint {",
      "      pli oe_lof oe_lof_upper mis_z syn_z oe_mis lof_z",
      "    }",
      "  }",
      "}",
      sep = "\n"
    ),
    reference_genome
  )
  res <- biohttp::post_json(
    GNOMAD_URL,
    body = list(query = query, variables = list(sym = cleaned)),
    source = "gnomAD",
    ...
  )
  # A GraphQL 200 carrying an errors array is a failure, except for
  # "Gene not found", which is how gnomAD answers for an unknown symbol.
  bad <- gnomad_variant_error(res)
  if (!is.null(bad)) {
    return(bad)
  }
  if (is.null(biohttp::pluck_at(res$data, "data", "gene"))) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      http = res$http,
      detail = paste0("gnomAD has no gene named ", cleaned)
    ))
  }
  parsed <- gnomad_parse_constraint(res$data, cleaned)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      http = res$http,
      detail = paste0("no gnomAD constraint for ", cleaned)
    ))
  }
  biohttp::status_ok(data = parsed, source = "gnomAD", http = res$http)
}

# Build one aliased GraphQL query covering a chunk of symbols. gnomAD takes one
# gene per `gene()` call, so many genes in one request means aliases.
gnomad_alias_query <- function(symbols, reference_genome) {
  aliases <- vapply(
    seq_along(symbols),
    function(i) {
      sprintf(
        paste0(
          'g%d: gene(gene_symbol: "%s", reference_genome: %s) ',
          "{ symbol gnomad_constraint ",
          "{ pli oe_lof oe_lof_upper mis_z syn_z oe_mis lof_z } }"
        ),
        i,
        symbols[[i]],
        reference_genome
      )
    },
    character(1)
  )
  paste0("{\n", paste(aliases, collapse = "\n"), "\n}")
}

#' Turn an aliased gnomAD constraint response into a table
#'
#' Needs no network. The batched query uses GraphQL aliases `g1`, `g2`, and so
#' on, so the response is keyed by alias instead of by symbol. Rows are mapped
#' back by alias index instead of by the echoed symbol, so the result stays
#' aligned even for a gene gnomAD does not return a symbol for.
#'
#' @param body A parsed gnomAD GraphQL response body.
#' @param symbols The gene symbols that were queried, in the order asked.
#'
#' @return A tibble with one row per entry in `symbols`, same order. A gene with
#'   no constraint block gets a row of `NA` instead of being dropped.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' body <- list(data = list(
#'   g1 = list(symbol = "BRAF", gnomad_constraint = list(oe_lof_upper = 0.23)),
#'   g2 = list(symbol = "TP53", gnomad_constraint = NULL)
#' ))
#' gnomad_parse_constraints(body, c("BRAF", "TP53"))
#'
#' @export
gnomad_parse_constraints <- function(body, symbols) {
  data <- biohttp::pluck_at(body, "data")
  rows <- lapply(seq_along(symbols), function(i) {
    entry <- biohttp::pluck_at(data, paste0("g", i))
    row <- gnomad_constraint_row(
      biohttp::pluck_at(entry, "gnomad_constraint"),
      symbols[[i]]
    )
    row %||% gnomad_empty_constraint_row(symbols[[i]])
  })
  do.call(rbind, rows)
}

gnomad_empty_constraint_row <- function(symbol) {
  tibble::tibble(
    symbol = as.character(symbol),
    pli = NA_real_,
    loeuf = NA_real_,
    oe_lof = NA_real_,
    oe_mis = NA_real_,
    mis_z = NA_real_,
    syn_z = NA_real_,
    lof_z = NA_real_
  )
}

#' Gene constraint for many genes
#'
#' The genes go out in batches through GraphQL aliases, so a gene list costs a
#' handful of requests and not one per gene. Each request carries at most
#' `chunk_size` genes, which keeps it under gnomAD's query cost cap of 25. The
#' default of 20 leaves some headroom under the cap.
#'
#' @section Failed chunks:
#' Each chunk's envelope is checked on its own. A chunk that failed gives a row
#' of `NA` per gene, with the envelope status in `status`, and the chunks that
#' succeeded are parsed as usual. The first failing envelope comes back only
#' when every chunk failed, so an outage still reads as one.
#'
#' A chunk counts as failed only when gnomAD sent no `data` at all. gnomAD
#' answers an unknown symbol in a batch with a 200, that alias `null` in
#' `data` and "Gene not found" in `errors`, while the other genes in the chunk
#' still get their answer. That gene is a row of `NA` with status `"ok"`,
#' because the chunk was answered.
#'
#' @section Errors inside an answered chunk:
#' Any message other than "Gene not found" means gnomAD failed on a gene, so
#' its row cannot read as a gene gnomAD does not know. gnomAD sends only the
#' text of a message, with nothing that names the gene it belongs to, and not
#' in the order the genes were asked. So when a chunk carries such a message,
#' every gene of the chunk that came back without data is a row of `NA` with
#' status `"error"`, and the genes that came back with data keep status
#' `"ok"`. When the chunk carries more messages than it has genes without
#' data, one of them belongs to a gene that has data, and every row of the
#' chunk is a row of `NA` with status `"error"`. The envelope's `detail` says
#' how many rows that is and quotes the first such message.
#'
#' When every gene that was sent ends as an error row or in a failed chunk,
#' no table comes back, so an outage that gnomAD answers with HTTP 200 still
#' reads as one. The result is the failing envelope of the first chunk when
#' its request failed, with the status that envelope has, such as `error` or
#' `rate_limited`. When the first chunk was answered with error messages, it
#' is an `error` envelope with the first message in `detail`.
#'
#' @section Repeated symbols:
#' A symbol that appears more than once is sent once. Every row that asked for
#' it carries the same answer, so the result still has one row per entry.
#'
#' @param symbols Gene symbols.
#' @param chunk_size Genes per request, between 1 and 25. A larger value is
#'   refused with an error, because gnomAD refuses a query over its cost cap.
#' @inheritParams gnomad_constraint
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per entry in
#'   `symbols`, in the same order: the columns of [gnomad_parse_constraint()]
#'   plus `status`. `status` is `"ok"` for a row whose chunk was answered, the
#'   failing envelope's status for a row whose chunk failed, `"error"` for a
#'   row gnomAD answered with an error message other than "Gene not found",
#'   and `"no_data"` for an entry with no usable symbol, which is never sent.
#'   When nothing that was sent got an answer, because every chunk failed or
#'   every gene sent is an error row, a failing envelope comes back instead of
#'   a table: the envelope of the first chunk's request when that request
#'   failed, whatever its status (`error`, `rate_limited`, `timeout`), and
#'   otherwise an `error` envelope with gnomAD's first message in `detail`.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(gnomad_constraints(c("BRAF", "TP53", "EGFR")))
#' }
#'
#' @export
gnomad_constraints <- function(
  symbols,
  reference_genome = "GRCh38",
  chunk_size = GNOMAD_CHUNK,
  ...
) {
  gnomad_check_chunk_size(chunk_size)
  cleaned <- vapply(
    symbols,
    function(symbol) clean_symbol(symbol) %||% NA_character_,
    character(1),
    USE.NAMES = FALSE
  )
  if (all(is.na(cleaned))) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      detail = "no usable gene symbols were supplied"
    ))
  }
  # Each distinct symbol goes out once. The rows are matched back by symbol
  # below, so a repeat costs no alias.
  usable <- unique(cleaned[!is.na(cleaned)])
  chunks <- split(usable, ceiling(seq_along(usable) / chunk_size))
  bodies <- lapply(
    chunks,
    function(chunk) {
      list(query = gnomad_alias_query(chunk, reference_genome))
    }
  )
  # post_json_many() sends the chunks in one batched call, and only the chunks
  # missing from the cache go over the wire.
  results <- biohttp::post_json_many(
    GNOMAD_URL,
    bodies = bodies,
    source = "gnomAD",
    ...
  )
  failures <- lapply(results, gnomad_chunk_error)
  failed <- Filter(Negate(is.null), failures)
  if (length(failed) == length(results)) {
    return(failed[[1]])
  }
  alias_errors <- lapply(seq_along(chunks), function(i) {
    if (!is.null(failures[[i]])) {
      return(list(failed = integer(), message = NULL))
    }
    gnomad_alias_errors(results[[i]], "g", length(chunks[[i]]))
  })
  outage <- gnomad_outage(failures, alias_errors, chunks, results)
  if (!is.null(outage)) {
    return(outage)
  }
  parsed <- lapply(seq_along(chunks), function(i) {
    bad <- failures[[i]]
    if (!is.null(bad)) {
      # A failed chunk yields NA rows instead of taking the whole call down.
      # Partial failure is the normal case across many genes.
      rows <- do.call(rbind, lapply(chunks[[i]], gnomad_empty_constraint_row))
      rows$status <- as.character(bad$status %||% "error")
      return(rows)
    }
    rows <- gnomad_parse_constraints(results[[i]]$data, chunks[[i]])
    # A gene gnomAD failed on keeps no data, whatever came back for it.
    failed_rows <- alias_errors[[i]]$failed
    for (j in failed_rows) {
      rows[j, ] <- gnomad_empty_constraint_row(chunks[[i]][[j]])
    }
    rows$status <- "ok"
    rows$status[failed_rows] <- "error"
    rows
  })
  table <- do.call(rbind, parsed)
  # Map back onto the caller's input, including repeats and the tokens that
  # were unusable. Those were never sent, so they are no_data.
  out <- do.call(
    rbind,
    lapply(cleaned, function(symbol) {
      if (is.na(symbol)) {
        row <- gnomad_empty_constraint_row(NA_character_)
        row$status <- "no_data"
        return(row)
      }
      table[match(symbol, table$symbol), , drop = FALSE]
    })
  )
  biohttp::envelope(
    "ok",
    data = out,
    source = "gnomAD",
    http = 200L,
    detail = gnomad_alias_detail(alias_errors, chunks, cleaned)
  )
}

# chunk_size has to stay inside gnomAD's cost cap. It is checked before any
# request is sent.
gnomad_check_chunk_size <- function(chunk_size) {
  usable <- is.numeric(chunk_size) &&
    length(chunk_size) == 1 &&
    !is.na(chunk_size) &&
    chunk_size >= 1 &&
    chunk_size <= GNOMAD_COST_CAP
  if (!usable) {
    stop(
      "chunk_size has to be between 1 and ",
      GNOMAD_COST_CAP,
      ", gnomAD's query cost cap per request",
      call. = FALSE
    )
  }
  invisible(chunk_size)
}

# The failing envelope of one batched chunk, or NULL when it was answered.
#
# A chunk failed only when gnomAD sent no `data` at all. An aliased query
# that names an unknown gene or variant still answers 200, with that alias
# null in `data` and "Gene not found" or "Variant not found" in `errors`.
# Reading any errors array as a failed chunk blanks every other entry in the
# chunk over one typo, so a null alias is left for the parser to turn into a
# row of NA. gnomad_alias_errors() then reads the messages of an answered
# chunk and fails the rows a message other than not-found can belong to.
gnomad_chunk_error <- function(res) {
  if (!isTRUE(res$ok)) {
    return(res)
  }
  if (!is.null(biohttp::pluck_at(res$data, "data"))) {
    return(NULL)
  }
  biohttp::graphql_error(res, "gnomAD") %||%
    biohttp::status_error(
      source = "gnomAD",
      http = res$http,
      error = "gnomAD returned no data.",
      detail = "the response carries no data field"
    )
}

# The aliases of an answered chunk that gnomAD failed on, as positions in the
# chunk, and the first message that says so. `prefix` is the alias letter, g
# or v, and `n` the number of aliases sent.
#
# A message in GNOMAD_NOT_FOUND is an answer. Any other message means gnomAD
# failed on some alias, and its row cannot read as "gnomAD has no record".
#
# gnomAD sends each error as a message and nothing else: no `path` that names
# the alias, no `locations` and no `extensions`. The order of the messages is
# not the order of the aliases either: for a present variant, an absent one
# and 99-100-A-T it lists "Invalid variant ID" before "Variant not found". So
# a message cannot be tied to an alias, and the reading is the safe one:
#
# * No other message: nothing failed.
# * Another message, and no more messages than aliases without data: every
#   message belongs to an alias without data. Those aliases all fail, the
#   not-found ones with them, since nothing tells them from each other. The
#   aliases with data were answered and stay.
# * More messages than aliases without data: one of them came from inside an
#   alias that has data, so every alias of the chunk fails.
gnomad_alias_errors <- function(res, prefix, n) {
  errors <- biohttp::pluck_at(res$data, "errors")
  if (is.null(errors) || length(errors) == 0) {
    return(list(failed = integer(), message = NULL))
  }
  messages <- vapply(errors, function(e) chr_at(e, "message"), character(1))
  other <- messages[!(messages %in% GNOMAD_NOT_FOUND)]
  if (length(other) == 0) {
    return(list(failed = integer(), message = NULL))
  }
  data <- biohttp::pluck_at(res$data, "data")
  empty <- which(vapply(
    seq_len(n),
    function(i) is.null(data[[paste0(prefix, i)]]),
    logical(1)
  ))
  list(
    failed = if (length(messages) > length(empty)) seq_len(n) else empty,
    message = if (is.na(other[[1]])) "an error with no message" else other[[1]]
  )
}

# The envelope to return when nothing that was sent got an answer, NULL when
# something did. A chunk gave no answer when its request failed, or when
# gnomad_alias_errors() failed every alias of it, as it does for a 200 with
# every alias null and a fault for each. A table full of error rows under an
# ok envelope would hide that outage, so the call fails as a whole: with the
# failing envelope of the first chunk when its request failed, and with the
# first message otherwise.
gnomad_outage <- function(failures, alias_errors, chunks, results) {
  unanswered <- vapply(
    seq_along(chunks),
    function(i) {
      !is.null(failures[[i]]) ||
        length(alias_errors[[i]]$failed) == length(chunks[[i]])
    },
    logical(1)
  )
  if (!all(unanswered)) {
    return(NULL)
  }
  if (!is.null(failures[[1]])) {
    return(failures[[1]])
  }
  biohttp::status_error(
    source = "gnomAD",
    http = results[[1]]$http,
    error = "gnomAD returned a query error.",
    detail = paste0(
      "gnomAD answered everything it was sent with an error message. The ",
      "first one: \"",
      alias_errors[[1]]$message,
      "\"."
    )
  )
}

# The `detail` for the rows gnomad_alias_errors() failed, NULL when there are
# none. `alias_errors` has one entry per chunk, `chunks` holds what each
# chunk sent, and `asked` is the caller's input after cleaning, so a repeated
# entry counts once per row. `total` is the number of rows in the result.
gnomad_alias_detail <- function(
  alias_errors,
  chunks,
  asked,
  total = length(asked)
) {
  failed <- unlist(lapply(seq_along(chunks), function(i) {
    chunks[[i]][alias_errors[[i]]$failed]
  }))
  if (length(failed) == 0) {
    return(NULL)
  }
  messages <- unlist(lapply(alias_errors, function(entry) entry$message))
  paste0(
    sum(asked %in% failed),
    " of ",
    total,
    " rows have status error inside a request gnomAD answered: the answer ",
    "carried an error message other than not-found. The first one: \"",
    messages[[1]],
    "\". gnomAD does not say which entry a message belongs to, so every ",
    "entry it can belong to is marked."
  )
}

# --- Variant frequency -------------------------------------------------------

#' Combine gnomAD per-ancestry counts into one frequency table
#'
#' Needs no network. Sums the exome and genome sample sets per ancestry group.
#'
#' Sex-split ids such as `nfe_XX` and the bare `XX`/`XY` breakdowns are dropped,
#' by keeping only the known ancestry codes, so the result is one row per
#' ancestry instead of a mix of ancestries and sexes.
#'
#' The samples with no assigned group are a row too. `gnomad_r4` calls that
#' bucket `remaining`. The `gnomad_r2` datasets, `gnomad_r3` and `exac` call
#' it `oth`, labelled "Other".
#'
#' @param exome_pops,genome_pops The `populations` lists from each sample set.
#'
#' @return A tibble of `pop`, `label`, `ac`, `an`, `af`, sorted by frequency
#'   descending. `NULL` when there is nothing to report.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' gnomad_parse_populations(
#'   list(list(id = "nfe", ac = 3, an = 1000)),
#'   list(list(id = "nfe", ac = 1, an = 500))
#' )
#'
#' @export
gnomad_parse_populations <- function(exome_pops, genome_pops) {
  # Exome and genome counts for the same ancestry group add together, so both
  # lists fold into one accumulator. The accumulator is passed in and
  # returned. A closure that assigns into its parent with `<<-` breaks when
  # the function is moved.
  add <- function(acc, pops) {
    for (pop in pops) {
      id <- biohttp::pluck_at(pop, "id")
      if (biohttp::is_blank(id) || !(id %in% names(GNOMAD_POP_LABELS))) {
        next
      }
      previous <- acc[[id]] %||% c(0, 0)
      acc[[id]] <- c(
        previous[[1]] + num_at(pop, "ac", default = 0),
        previous[[2]] + num_at(pop, "an", default = 0)
      )
    }
    acc
  }
  acc <- add(list(), exome_pops)
  acc <- add(acc, genome_pops)
  if (length(acc) == 0) {
    return(NULL)
  }
  ids <- names(acc)
  # The counts are unnamed here. acc is a named list, so vapply carries the
  # ancestry code through as a names attribute, and a named column reads back
  # as a named vector for every downstream caller.
  counts <- unname(vapply(acc, function(v) v[[1]], numeric(1)))
  totals <- unname(vapply(acc, function(v) v[[2]], numeric(1)))
  out <- tibble::tibble(
    pop = ids,
    label = unname(GNOMAD_POP_LABELS[ids]),
    ac = counts,
    an = totals,
    af = ifelse(totals > 0, counts / totals, NA_real_)
  )
  out$label[is.na(out$label)] <- out$pop[is.na(out$label)]
  out <- out[out$an > 0, , drop = FALSE]
  if (nrow(out) == 0) {
    return(NULL)
  }
  out[order(-out$af), , drop = FALSE]
}

# Normalize one frequency block (exome or genome), or NULL when gnomAD has no
# data for that sample set.
gnomad_freq_part <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  list(af = num_at(x, "af"), ac = num_at(x, "ac"), an = num_at(x, "an"))
}

#' Turn a gnomAD variant response into a frequency record
#'
#' Needs no network.
#'
#' @param body A parsed gnomAD GraphQL response body.
#' @param dataset The dataset that was queried, carried through to the result.
#'
#' @return A list of `variant_id`, `dataset`, `exome`, `genome`, and
#'   `populations`, or `NULL` when the body carries no variant.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' body <- list(data = list(variant = list(
#'   variant_id = "7-140753336-A-T",
#'   exome = list(af = 0.001, ac = 2, an = 2000)
#' )))
#' gnomad_parse_frequency(body)$variant_id
#'
#' @export
gnomad_parse_frequency <- function(body, dataset = GNOMAD_DATASET) {
  variant <- biohttp::pluck_at(body, "data", "variant")
  if (is.null(variant)) {
    return(NULL)
  }
  list(
    variant_id = chr_at(variant, "variant_id"),
    dataset = dataset,
    exome = gnomad_freq_part(biohttp::pluck_at(variant, "exome")),
    genome = gnomad_freq_part(biohttp::pluck_at(variant, "genome")),
    populations = gnomad_parse_populations(
      biohttp::pluck_at(variant, "exome", "populations"),
      biohttp::pluck_at(variant, "genome", "populations")
    )
  )
}

#' Population allele frequency for a variant
#'
#' Looked up by rsID, which is what gnomAD's variant query takes.
#'
#' @section An rsID does not identify an allele:
#' `7:g.140753336A>T` and `7:g.140753336A>C` both map to `rs113488022`. Any
#' lookup routed through an rsID is therefore lossy, and it fails silently:
#' the answer looks plausible. The canonical key is
#' `(assembly, chromosome, position, ref, alt)`.
#'
#' For a multi-allelic site, use [gnomad_frequency_by_id()], which names one
#' allele.
#'
#' @param rsid A dbSNP rsID.
#' @param dataset The gnomAD dataset.
#' @param ... Passed to [biohttp::post_json()].
#'
#' @return A biohttp envelope whose `data` is the list described in
#'   [gnomad_parse_frequency()]. `no_data` when gnomAD has no record of the
#'   rsID. Any other error from gnomAD is an `error` envelope.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(gnomad_frequency("rs113488022"))
#' }
#'
#' @export
gnomad_frequency <- function(rsid, dataset = GNOMAD_DATASET, ...) {
  if (biohttp::is_blank(rsid)) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      detail = "no rsID was supplied"
    ))
  }
  query <- sprintf(
    paste(
      "query($rsid: String!) {",
      "  variant(rsid: $rsid, dataset: %s) {",
      "    variant_id",
      "    exome { af ac an populations { id ac an } }",
      "    genome { af ac an populations { id ac an } }",
      "  }",
      "}",
      sep = "\n"
    ),
    dataset
  )
  res <- biohttp::post_json(
    GNOMAD_URL,
    body = list(query = query, variables = list(rsid = as.character(rsid))),
    source = "gnomAD",
    ...
  )
  # "Variant not found" is how gnomAD answers for an rsID it has no record
  # of. That is no_data, not a failed query.
  bad <- gnomad_variant_error(res)
  if (!is.null(bad)) {
    return(bad)
  }
  parsed <- gnomad_parse_frequency(res$data, dataset)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      http = res$http,
      detail = paste0("gnomAD has no record for ", rsid)
    ))
  }
  biohttp::status_ok(data = parsed, source = "gnomAD", http = res$http)
}

# --- Variant frequency by id -------------------------------------------------

# The selection set for one variant, shared by the single and the batched
# query so the two cannot drift. `homozygote_count` is what gnomAD calls
# nhomalt. The faf95 block is the filtering allele frequency, and `filters` is
# the list of VCF filters the site failed, empty when it passed.
GNOMAD_VARIANT_FIELDS <- paste(
  "variant_id rsids",
  "exome { af ac an homozygote_count filters",
  "  faf95 { popmax popmax_population } populations { id ac an } }",
  "genome { af ac an homozygote_count filters",
  "  faf95 { popmax popmax_population } populations { id ac an } }"
)

#' Build a gnomAD variant id from variant components
#'
#' Needs no network. gnomAD's variant query takes `chrom-pos-ref-alt`, with no
#' `chr` prefix and the alleles in upper case. Vectorised over its arguments.
#'
#' @inheritParams vep_region
#'
#' @return A character vector of ids such as `"1-55516888-G-GA"`.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' gnomad_variant_id("chr1", 55516888, "g", "ga")
#'
#' @export
gnomad_variant_id <- function(chrom, pos, ref, alt) {
  paste(
    sub("^chr", "", as.character(chrom), ignore.case = TRUE),
    as.integer(pos),
    toupper(as.character(ref)),
    toupper(as.character(alt)),
    sep = "-"
  )
}

# The assembly a dataset's ids are on. The variant query is keyed by dataset
# alone, so this lets a caller's reference_genome be checked against the
# dataset.
gnomad_dataset_genome <- function(dataset) {
  if (grepl("^(gnomad_r2|exac)", dataset)) "GRCh37" else "GRCh38"
}

# One variant object to one tibble row.
gnomad_variant_row <- function(variant, variant_id) {
  if (is.null(variant)) {
    return(NULL)
  }
  exome <- biohttp::pluck_at(variant, "exome")
  genome <- biohttp::pluck_at(variant, "genome")
  rsids <- unlist(biohttp::pluck_at(variant, "rsids"), use.names = FALSE)
  # The group maximum, derived: exome and genome counts fold together per
  # ancestry group, the bottlenecked groups are left out, and the group with
  # the highest frequency is reported. gnomad_parse_populations() returns the
  # table sorted by frequency, so the first surviving row is the answer.
  populations <- gnomad_parse_populations(
    biohttp::pluck_at(exome, "populations"),
    biohttp::pluck_at(genome, "populations")
  )
  grpmax <- NULL
  if (!is.null(populations)) {
    eligible <- populations[!(populations$pop %in% GNOMAD_GRPMAX_EXCLUDED), ]
    if (nrow(eligible) > 0) {
      grpmax <- eligible[1, ]
    }
  }
  faf <- gnomad_faf95(exome, genome)
  filters <- unique(c(
    unlist(biohttp::pluck_at(exome, "filters"), use.names = FALSE),
    unlist(biohttp::pluck_at(genome, "filters"), use.names = FALSE)
  ))
  tibble::tibble(
    variant_id = as.character(variant_id),
    rsid = if (length(rsids) == 0) NA_character_ else as.character(rsids[[1]]),
    exome_af = num_at(exome, "af"),
    exome_ac = num_at(exome, "ac"),
    exome_an = num_at(exome, "an"),
    exome_nhomalt = num_at(exome, "homozygote_count"),
    genome_af = num_at(genome, "af"),
    genome_ac = num_at(genome, "ac"),
    genome_an = num_at(genome, "an"),
    genome_nhomalt = num_at(genome, "homozygote_count"),
    grpmax_af = if (is.null(grpmax)) NA_real_ else grpmax$af,
    grpmax_an = if (is.null(grpmax)) NA_real_ else grpmax$an,
    grpmax_id = if (is.null(grpmax)) NA_character_ else grpmax$pop,
    faf95 = faf$value,
    faf95_pop = faf$pop,
    filters = if (length(filters) == 0) {
      NA_character_
    } else {
      paste(filters, collapse = ";")
    }
  )
}

# The higher of the exome and genome filtering allele frequencies, with the
# group it belongs to.
gnomad_faf95 <- function(exome, genome) {
  candidates <- list(
    biohttp::pluck_at(exome, "faf95"),
    biohttp::pluck_at(genome, "faf95")
  )
  best <- list(value = NA_real_, pop = NA_character_)
  for (candidate in candidates) {
    value <- num_at(candidate, "popmax")
    if (!is.na(value) && (is.na(best$value) || value > best$value)) {
      best <- list(value = value, pop = chr_at(candidate, "popmax_population"))
    }
  }
  best
}

gnomad_empty_variant_row <- function(variant_id) {
  tibble::tibble(
    variant_id = as.character(variant_id),
    rsid = NA_character_,
    exome_af = NA_real_,
    exome_ac = NA_real_,
    exome_an = NA_real_,
    exome_nhomalt = NA_real_,
    genome_af = NA_real_,
    genome_ac = NA_real_,
    genome_an = NA_real_,
    genome_nhomalt = NA_real_,
    grpmax_af = NA_real_,
    grpmax_an = NA_real_,
    grpmax_id = NA_character_,
    faf95 = NA_real_,
    faf95_pop = NA_character_,
    filters = NA_character_
  )
}

#' Turn a gnomAD variant response into a frequency row
#'
#' Needs no network. The flat, one-row form of a variant record, for a variant
#' table that wants a frequency per row. [gnomad_parse_frequency()] is the
#' nested form with the per-ancestry table.
#'
#' @section grpmax is derived:
#' The API does not serve a group maximum. It is computed here from the
#' per-group counts, exome and genome summed, leaving out the bottlenecked
#' groups and the remaining bucket (`remaining`, or `oth` in the `gnomad_r2`
#' datasets, `gnomad_r3` and `exac`) the same way gnomAD does. See
#' `GNOMAD_GRPMAX_EXCLUDED`.
#'
#' @param body A parsed gnomAD GraphQL response body.
#' @param variant_id The id that was queried, carried through to the row.
#'
#' @return A one-row tibble of `variant_id`, `rsid`, `exome_af`, `exome_ac`,
#'   `exome_an`, `exome_nhomalt`, `genome_af`, `genome_ac`, `genome_an`,
#'   `genome_nhomalt`, `grpmax_af`, `grpmax_an`, `grpmax_id`, `faf95`,
#'   `faf95_pop`, and `filters`. `NULL` when the body carries no variant,
#'   which is how gnomAD answers for a variant it has never seen.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' body <- list(data = list(variant = list(
#'   variant_id = "17-7676154-G-C",
#'   rsids = list("rs1042522"),
#'   exome = list(af = 0.72, ac = 1046941, an = 1461558, homozygote_count = 380188)
#' )))
#' gnomad_parse_variant(body, "17-7676154-G-C")
#'
#' @export
gnomad_parse_variant <- function(body, variant_id = NA_character_) {
  variant <- biohttp::pluck_at(body, "data", "variant")
  gnomad_variant_row(variant, variant_id)
}

# An errors array that only says "Variant not found" or "Gene not found" is
# not a failed query. gnomAD answers an absent variant or gene with a 200, the
# field null in data, and that message in errors. Treating it as
# biohttp::graphql_error() does would turn every rare variant and every
# unknown symbol into an error envelope. Anything else in the array is a real
# failure. The single lookups use this, and the batches use
# gnomad_chunk_error().
gnomad_variant_error <- function(res) {
  if (!isTRUE(res$ok)) {
    return(res)
  }
  errors <- res$data$errors
  if (is.null(errors) || length(errors) == 0) {
    return(NULL)
  }
  messages <- vapply(errors, function(e) chr_at(e, "message"), character(1))
  if (all(messages %in% GNOMAD_NOT_FOUND)) {
    return(NULL)
  }
  biohttp::graphql_error(res, "gnomAD")
}

#' Population allele frequency for a variant, by id
#'
#' Looked up by `chrom-pos-ref-alt`, which names one allele. This is
#' the lookup [gnomad_frequency()] cannot do, because an rsID is shared by
#' every allele at a site.
#'
#' @section Mitochondrial variants:
#' gnomAD keeps mitochondrial variants in a separate table, with heteroplasmy
#' counts in place of allele counts, and this client does not read it. An id
#' on chromosome `M` or `MT` is `no_data` with a `detail` that says so, and no
#' request is made.
#'
#' @section Chromosomes:
#' gnomAD reads a variant id on chromosomes 1 to 22, X and Y, and answers
#' "Invalid variant ID" for any other name. An id that names another
#' chromosome, such as `99-100-A-T`, is `no_data` with a `detail` that says
#' so, and no request is made.
#'
#' gnomAD takes a dash, a colon, a space, a tab, a slash, an underscore, a
#' dot or a pipe between the four parts of an id, so `17:7676154:G:C` and
#' `17 7676154 G C` are the same variant as `17-7676154-G-C`. The chromosome
#' is read as the letters and digits before the first of those, in every
#' form, and the same holds for the mitochondrial names.
#'
#' @param variant_id A gnomAD variant id, see [gnomad_variant_id()].
#'   Surrounding spaces are trimmed.
#' @param dataset The gnomAD dataset. `gnomad_r4` is GRCh38; the `gnomad_r2`
#'   datasets and `exac` are GRCh37.
#' @param reference_genome The assembly the id is on. The variant query is
#'   keyed by dataset alone, so this is checked against `dataset` and a
#'   mismatch is refused, not sent, because gnomAD would answer with
#'   whatever sits at those coordinates on the other assembly.
#' @param ... Passed to [biohttp::post_json()].
#'
#' @return A biohttp envelope whose `data` is the one-row tibble described in
#'   [gnomad_parse_variant()]. `no_data` when gnomAD has no record of the
#'   variant, for a mitochondrial id, and for an id on a chromosome other
#'   than 1 to 22, X or Y.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(gnomad_frequency_by_id("17-7676154-G-C"))
#' }
#'
#' @export
gnomad_frequency_by_id <- function(
  variant_id,
  dataset = GNOMAD_DATASET,
  reference_genome = "GRCh38",
  ...
) {
  if (biohttp::is_blank(variant_id)) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      detail = "no variant id was supplied"
    ))
  }
  # Trimmed, because gnomAD answers " 1-1-A-T" with "Invalid variant ID".
  variant_id <- trimws(as.character(variant_id))
  # The chromosome is checked only on an id in several parts. gnomAD takes
  # many separators between them, see gnomad_id_chromosome().
  chromosome <- gnomad_id_chromosome(variant_id)
  in_parts <- gnomad_id_has_parts(variant_id)
  if (isTRUE(in_parts & chromosome %in% GNOMAD_MITO_CHROMOSOMES)) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      detail = paste0(
        variant_id,
        " is a mitochondrial variant, and ",
        GNOMAD_MITO_NOTE
      )
    ))
  }
  if (isTRUE(in_parts & !(chromosome %in% GNOMAD_CHROMOSOMES))) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      detail = paste0(
        variant_id,
        " is not sent: gnomAD reads a variant id on chromosomes 1 to 22, X ",
        "and Y only"
      )
    ))
  }
  if (!identical(gnomad_dataset_genome(dataset), reference_genome)) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      detail = paste0(dataset, " is not on ", reference_genome)
    ))
  }
  query <- sprintf(
    paste(
      "query($id: String!) {",
      "  variant(variantId: $id, dataset: %s) {",
      "    %s",
      "  }",
      "}",
      sep = "\n"
    ),
    dataset,
    GNOMAD_VARIANT_FIELDS
  )
  res <- biohttp::post_json(
    GNOMAD_URL,
    body = list(query = query, variables = list(id = variant_id)),
    source = "gnomAD",
    ...
  )
  bad <- gnomad_variant_error(res)
  if (!is.null(bad)) {
    return(bad)
  }
  parsed <- gnomad_parse_variant(res$data, variant_id)
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      http = res$http,
      detail = paste0("gnomAD has no record for ", variant_id)
    ))
  }
  biohttp::status_ok(data = parsed, source = "gnomAD", http = res$http)
}

# One aliased query covering a chunk of variant ids, v1, v2, and so on.
gnomad_variant_alias_query <- function(variant_ids, dataset) {
  aliases <- vapply(
    seq_along(variant_ids),
    function(i) {
      sprintf(
        'v%d: variant(variantId: "%s", dataset: %s) { %s }',
        i,
        variant_ids[[i]],
        dataset,
        GNOMAD_VARIANT_FIELDS
      )
    },
    character(1)
  )
  paste0("{\n", paste(aliases, collapse = "\n"), "\n}")
}

#' Turn an aliased gnomAD variant response into a table
#'
#' Needs no network. The batched query uses aliases `v1`, `v2`, and so on, so
#' rows are mapped back by alias index instead of by the echoed id. A variant
#' gnomAD has not seen comes back as `null` under its alias, with a "Variant not
#' found" entry in `errors`, and becomes a row of `NA`.
#'
#' @param body A parsed gnomAD GraphQL response body.
#' @param variant_ids The ids that were queried, in the order asked.
#'
#' @return A tibble with one row per entry in `variant_ids`, same order. See
#'   [gnomad_parse_variant()] for the columns.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' body <- list(data = list(
#'   v1 = list(variant_id = "17-7676154-G-C", exome = list(af = 0.72)),
#'   v2 = NULL
#' ))
#' gnomad_parse_variants(body, c("17-7676154-G-C", "17-7676154-G-GTTTTT"))
#'
#' @export
gnomad_parse_variants <- function(body, variant_ids) {
  data <- biohttp::pluck_at(body, "data")
  rows <- lapply(seq_along(variant_ids), function(i) {
    row <- gnomad_variant_row(
      biohttp::pluck_at(data, paste0("v", i)),
      variant_ids[[i]]
    )
    row %||% gnomad_empty_variant_row(variant_ids[[i]])
  })
  do.call(rbind, rows)
}

#' Population allele frequency for many variants
#'
#' The variants go out in batches through GraphQL aliases, at most
#' `chunk_size` per request, to stay under gnomAD's query cost cap of 25. The
#' batches are sent through [biohttp::post_json_many()], so only the chunks
#' missing from the cache go over the wire.
#'
#' @section Failed chunks:
#' Each chunk's envelope is checked on its own. A chunk that failed gives a row
#' of `NA` per variant, with the envelope status in `status`, and the chunks
#' that succeeded are parsed as usual. The first failing envelope comes back
#' only when every chunk failed, so an outage still reads as one.
#'
#' A chunk counts as failed only when gnomAD sent no `data` at all. A variant
#' gnomAD has no record of comes back `null` under its alias, with
#' "Variant not found" in `errors`, and the rest of the chunk still answers.
#' That variant is a row of `NA` with status `"ok"`, because that is an
#' answer.
#'
#' @section Errors inside an answered chunk:
#' Any message other than "Variant not found" means gnomAD failed on a
#' variant, so its row cannot read as a variant gnomAD has no record of.
#' gnomAD sends only the text of a message, with nothing that names the
#' variant it belongs to, and not in the order the variants were asked. So
#' when a chunk carries such a message, every variant of the chunk that came
#' back without data is a row of `NA` with status `"error"`, and the variants
#' that came back with data keep status `"ok"`. A variant gnomAD has no
#' record of is among the error rows then, because nothing tells it from the
#' one that failed. When the chunk carries more messages than it has variants
#' without data, one of them belongs to a variant that has data, and every
#' row of the chunk is a row of `NA` with status `"error"`. The envelope's
#' `detail` says how many rows that is and quotes the first such message.
#'
#' When every variant that was sent ends as an error row or in a failed
#' chunk, no table comes back, so an outage that gnomAD answers with HTTP 200
#' still reads as one. The result is the failing envelope of the first chunk
#' when its request failed, with the status that envelope has, such as
#' `error` or `rate_limited`. When the first chunk was answered with error
#' messages, it is an `error` envelope with the first message in `detail`.
#'
#' @section Ids are checked before they are sent:
#' Each id is trimmed of surrounding spaces and then has to have the
#' `chrom-pos-ref-alt` shape [gnomad_variant_id()] builds: letters or digits
#' for the chromosome, digits for the position, and only A, C, G or T in each
#' allele, in either case. An id of any other shape gets a row of `NA` with
#' status `"no_data"` and is never sent, because the batched query carries
#' each id in its text.
#'
#' The chromosome has to be 1 to 22, X or Y, with or without a `chr` prefix,
#' in either case. gnomAD answers "Invalid variant ID" for any other name,
#' and one such message in a request would turn every variant of that request
#' that gnomAD has no record of into an error row, see the section on errors
#' inside an answered chunk. An id on another chromosome, such as
#' `99-100-A-T`, gets a row of `NA` with status `"no_data"` and is never
#' sent. `M` and `MT` are covered in the section on mitochondrial variants.
#'
#' @section Mitochondrial variants:
#' gnomAD keeps mitochondrial variants in a separate table, with heteroplasmy
#' counts in place of allele counts, and this client does not read it. An id
#' on chromosome `M` or `MT` gets a row of `NA` with status `"no_data"` and is
#' never sent. The envelope's `detail` says how many ids that was, and counts
#' one written with another separator too, such as `MT 3243 A G`. When every
#' usable id is mitochondrial, the envelope is `no_data` with the same reason.
#'
#' @param variant_ids gnomAD variant ids, see [gnomad_variant_id()].
#' @param chunk_size Variants per request, between 1 and 25. A larger value is
#'   refused with an error, because gnomAD refuses a query over its cost cap.
#' @inheritParams gnomad_frequency_by_id
#' @param ... Passed to [biohttp::post_json_many()].
#'
#' @return A biohttp envelope whose `data` is a tibble with one row per entry
#'   in `variant_ids`, in the same order: the columns of
#'   [gnomad_parse_variant()] plus `status`. `status` is `"ok"` for a row
#'   whose chunk was answered, the failing envelope's status for a row whose
#'   chunk failed, `"error"` for a row gnomAD answered with an error message
#'   other than "Variant not found", and `"no_data"` for a blank, malformed or
#'   mitochondrial id and for an id on a chromosome other than 1 to 22, X or
#'   Y, none of which is sent. `variant_id` is the caller's id with
#'   surrounding spaces trimmed.
#'   When nothing that was sent got an answer, because every chunk failed or
#'   every variant sent is an error row, a failing envelope comes back instead
#'   of a table: the envelope of the first chunk's request when that request
#'   failed, whatever its status (`error`, `rate_limited`, `timeout`), and
#'   otherwise an `error` envelope with gnomAD's first message in `detail`.
#'   `no_data` when no id has the right shape.
#'
#' @inherit gnomad_constraint references
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(gnomad_frequencies(
#'   c("17-7676154-G-C", "7-117559590-ATCT-A")
#' ))
#' }
#'
#' @export
gnomad_frequencies <- function(
  variant_ids,
  dataset = GNOMAD_DATASET,
  reference_genome = "GRCh38",
  chunk_size = GNOMAD_CHUNK,
  ...
) {
  gnomad_check_chunk_size(chunk_size)
  # The ids are trimmed first, because gnomAD answers " 1-1-A-T" with
  # "Invalid variant ID". The shape check keeps a quote or a brace out of the
  # query text, since each id is pasted into it. grepl() is FALSE for NA.
  ids <- trimws(as.character(variant_ids %||% character()))
  valid <- grepl(GNOMAD_VARIANT_ID_PATTERN, ids, ignore.case = TRUE)
  # A mitochondrial id is never sent. "Variant not found" from the variant
  # query would read as a variant gnomAD has never seen. It counts as a
  # mitochondrial id in every separator form gnomAD takes, though the dash
  # shape is the only one the batch sends, see gnomad_id_chromosome().
  mito <- gnomad_id_has_parts(ids) &
    gnomad_id_chromosome(ids) %in% GNOMAD_MITO_CHROMOSOMES
  # An id on a chromosome gnomAD does not read is not sent either. gnomAD
  # answers "Invalid variant ID" for it, and that message would turn every
  # absent variant of its request into an error row.
  valid <- valid &
    !mito &
    gnomad_id_chromosome(ids) %in% GNOMAD_CHROMOSOMES
  mito_detail <- if (any(mito)) {
    paste0(
      "mitochondrial variant ids not looked up: ",
      sum(mito),
      ". ",
      GNOMAD_MITO_NOTE,
      "."
    )
  }
  usable <- unique(ids[valid])
  if (length(usable) == 0) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      detail = mito_detail %||% "no usable variant ids were supplied"
    ))
  }
  if (!identical(gnomad_dataset_genome(dataset), reference_genome)) {
    return(biohttp::status_no_data(
      source = "gnomAD",
      detail = paste0(dataset, " is not on ", reference_genome)
    ))
  }
  chunks <- split(usable, ceiling(seq_along(usable) / chunk_size))
  bodies <- lapply(chunks, function(chunk) {
    list(query = gnomad_variant_alias_query(chunk, dataset))
  })
  results <- biohttp::post_json_many(
    GNOMAD_URL,
    bodies = bodies,
    source = "gnomAD",
    ...
  )
  failures <- lapply(results, gnomad_chunk_error)
  failed <- Filter(Negate(is.null), failures)
  if (length(failed) == length(results)) {
    return(failed[[1]])
  }
  alias_errors <- lapply(seq_along(chunks), function(i) {
    if (!is.null(failures[[i]])) {
      return(list(failed = integer(), message = NULL))
    }
    gnomad_alias_errors(results[[i]], "v", length(chunks[[i]]))
  })
  outage <- gnomad_outage(failures, alias_errors, chunks, results)
  if (!is.null(outage)) {
    return(outage)
  }
  parsed <- lapply(seq_along(chunks), function(i) {
    bad <- failures[[i]]
    if (!is.null(bad)) {
      rows <- do.call(rbind, lapply(chunks[[i]], gnomad_empty_variant_row))
      rows$status <- as.character(bad$status %||% "error")
      return(rows)
    }
    rows <- gnomad_parse_variants(results[[i]]$data, chunks[[i]])
    # A variant gnomAD failed on keeps no data, whatever came back for it.
    failed_rows <- alias_errors[[i]]$failed
    for (j in failed_rows) {
      rows[j, ] <- gnomad_empty_variant_row(chunks[[i]][[j]])
    }
    rows$status <- "ok"
    rows$status[failed_rows] <- "error"
    rows
  })
  table <- do.call(rbind, parsed)
  # Map back onto the caller's input, including repeats and the ids that
  # were never sent, which are no_data: the blank, the malformed, the
  # mitochondrial and those on a chromosome gnomAD does not read.
  out <- do.call(
    rbind,
    lapply(seq_along(ids), function(i) {
      hit <- if (valid[[i]]) match(ids[[i]], table$variant_id) else NA
      if (is.na(hit)) {
        row <- gnomad_empty_variant_row(ids[[i]])
        row$status <- "no_data"
        return(row)
      }
      table[hit, , drop = FALSE]
    })
  )
  details <- c(
    mito_detail,
    gnomad_alias_detail(alias_errors, chunks, ids[valid], total = length(ids))
  )
  biohttp::envelope(
    "ok",
    data = out,
    source = "gnomAD",
    http = 200L,
    detail = if (length(details) > 0) paste(details, collapse = " ")
  )
}
