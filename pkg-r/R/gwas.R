# GWAS Catalog: the published trait associations for a variant or a gene.
#
# One GET to the associations endpoint of the NHGRI-EBI GWAS Catalog REST API
# v2, keyed by `rs_id` for a variant or `mapped_gene` for a gene, then one GET
# for each further page. A v1 request gets HTTP 410: the Catalog retired v1
# in August 2026.
#
# The live service sends HAL, not the page shape in the OpenAPI spec: the
# records sit in `_embedded.associations`, next to `_links` and `page`. An
# empty answer has no `_embedded` key, only `page` with `totalElements` 0,
# and the same empty page comes back for a gene the Catalog does not know and
# for a page past the last one. Pages are zero-based, and `size=501` gets
# HTTP 400.
#
# The time for a page grows with its size and varies a lot. A 20-record page
# can take more than 30 seconds, and a 500-record page can fail with HTTP 500
# after about two minutes. So the default page is 25 records and the default
# timeout is 60 seconds, against 15 in biohttp.
#
# An odds-ratio row carries `or_per_copy_num`, a number, and `or_value`, a
# string, and its `beta` is "-". A beta row has no odds-ratio keys, and its
# beta is one string such as "0.05 % HbA1C decrease". The spec also lists
# `beta_num`, `beta_unit` and `beta_direction`, which the live API does not
# send, so the string is split into number, unit and direction. Trait ids in
# `efo_traits[].efo_id` include MONDO, HP and OBA ids, written MONDO_0005148,
# and pass through as given.
#
# The Catalog allows 100 requests a minute and 15 a second per IP address.
# httr2 enforces two limits at once only from version 1.2.3, so one token
# bucket stays under both. The bucket is keyed on its own name,
# www.ebi.ac.uk/gwas, because QuickGO and InterPro also live on www.ebi.ac.uk,
# and httr2 replaces the bucket for a key when a request arrives with a
# different spec.
#
# Docs: https://www.ebi.ac.uk/gwas/docs/programmatic-access/rest-api/

GWAS_URL <- "https://www.ebi.ac.uk/gwas/rest/api/v2"
GWAS_WEB <- "https://www.ebi.ac.uk/gwas/studies"

# The largest page the API accepts.
GWAS_PAGE_MAX <- 500L

# 10 tokens refilled over 10 seconds: at most 11 requests in a second and 70
# in a minute, under the documented 15 and 100.
GWAS_THROTTLE <- list(
  capacity = 10,
  fill_time_s = 10,
  realm = "www.ebi.ac.uk/gwas"
)

# The Catalog's marks for a value that is not known.
GWAS_NOT_REPORTED <- c("", "?", "-", "NR", "[NR]")

# Turn the Catalog's not-known marks into NA. Vectorised.
gwas_known <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% GWAS_NOT_REPORTED] <- NA_character_
  x
}

# Join one field of an array inside each record, "; " between values, NA when
# there are none. `key` picks a field from each element of an array of
# objects; without it the array holds strings.
gwas_join <- function(records, field, key = NULL) {
  vapply(
    records,
    function(rec) {
      items <- biohttp::pluck_at(rec, field)
      if (is.null(items) || length(items) == 0) {
        return(NA_character_)
      }
      values <- vapply(
        items,
        function(item) {
          value <- if (is.null(key)) item else biohttp::pluck_at(item, key)
          if (length(value) == 0) NA_character_ else as.character(value)[[1]]
        },
        character(1)
      )
      values <- values[!is.na(values) & nzchar(trimws(values))]
      if (length(values) == 0) NA_character_ else paste(values, collapse = "; ")
    },
    character(1)
  )
}

# The risk allele of each record. A record whose every allele is "?" has none.
# A haplotype keeps a "?" among known alleles, so the positions still line up
# with `rsid`.
gwas_risk_allele <- function(records) {
  vapply(
    records,
    function(rec) {
      alleles <- biohttp::pluck_at(rec, "snp_allele")
      if (is.null(alleles) || length(alleles) == 0) {
        return(NA_character_)
      }
      values <- vapply(alleles, chr_at, character(1), key = "effect_allele")
      if (all(is.na(gwas_known(values)))) {
        return(NA_character_)
      }
      values[is.na(values)] <- "?"
      paste(values, collapse = "; ")
    },
    character(1)
  )
}

# Split the Catalog's beta text, such as "0.05 % HbA1C decrease", into its
# number, unit and direction. Text with no leading number, such as the "-" of
# an odds-ratio row, gives NA in all three. Vectorised.
gwas_split_beta <- function(text) {
  pattern <- paste0(
    "^([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)",
    "\\s*(.*?)\\s*(increase|decrease)?$"
  )
  parts <- regmatches(
    trimws(text),
    regexec(pattern, trimws(text), perl = TRUE)
  )
  part <- function(i) {
    vapply(
      parts,
      function(p) {
        if (length(p) < 4 || !nzchar(p[[i]])) NA_character_ else p[[i]]
      },
      character(1)
    )
  }
  list(
    beta = suppressWarnings(as.numeric(part(2))),
    unit = part(3),
    direction = part(4)
  )
}

#' Turn a GWAS Catalog associations page into a table
#'
#' Needs no network. Reads the `_embedded.associations` array that the live v2
#' API sends, one row per association, in the order the API listed them.
#'
#' P-values below the range of a double arrive as `0` in `p_value`, so
#' `neg_log10_p` is computed from the mantissa and exponent the Catalog keeps,
#' and stays finite. The Catalog's marks for a value that is not known, `"?"`
#' for a risk allele and `"NR"` for a frequency or an interval, become `NA`.
#'
#' @param body A parsed GWAS Catalog v2 `associations` response.
#'
#' @return A tibble with one row per association and these columns:
#'   `association_id`; `rsid`; `risk_allele`, `NA` when the Catalog writes
#'   `"?"`; `risk_allele_frequency`; `p_value`, which is `0` when the p-value
#'   is below the range of a double; `neg_log10_p`, minus the base-10 log of
#'   the p-value, from its mantissa and exponent; `p_value_context`, such as a
#'   subgroup; `odds_ratio`; `beta`, the number as reported; `beta_unit`;
#'   `beta_direction`, `"increase"` or `"decrease"`; `ci_lower`; `ci_upper`;
#'   `ci_text`, the interval as reported; `trait`, the trait as the paper
#'   reported it; `efo_id` and `efo_trait`, the ontology terms the Catalog
#'   maps the trait to; `mapped_genes`; `location`, chromosome and position;
#'   `study_accession`, the GCST accession; `pubmed_id`; `first_author`; and
#'   `source_url`, the study page. A field with several values, such as two
#'   traits or the SNPs of a haplotype, is joined with `"; "`. `NULL` when
#'   there are no associations.
#'
#' @inherit gwas_associations references
#'
#' @examples
#' body <- list(`_embedded` = list(associations = list(list(
#'   association_id = 15523,
#'   p_value = 2e-51,
#'   pvalue_mantissa = 2,
#'   pvalue_exponent = -51,
#'   or_per_copy_num = 1.4,
#'   beta = "-",
#'   risk_frequency = "NR",
#'   efo_traits = list(list(
#'     efo_id = "MONDO_0005148",
#'     efo_trait = "type 2 diabetes mellitus"
#'   )),
#'   reported_trait = list("Type 2 diabetes"),
#'   snp_allele = list(list(rs_id = "rs7903146", effect_allele = "T")),
#'   mapped_genes = list("TCF7L2"),
#'   accession_id = "GCST000712",
#'   pubmed_id = "20581827"
#' ))))
#' gwas_parse_associations(body)
#'
#' @export
gwas_parse_associations <- function(body) {
  records <- biohttp::pluck_at(body, "_embedded", "associations")
  if (is.null(records) || length(records) == 0) {
    return(NULL)
  }
  association_id <- col_chr(records, "association_id")
  keep <- !is.na(association_id) & nzchar(association_id)
  if (!any(keep)) {
    return(NULL)
  }
  records <- records[keep]
  # Subset once, outside tibble(). Inside it, a name already built as a column
  # would be subset a second time.
  ids <- association_id[keep]

  mantissa <- col_num(records, "pvalue_mantissa")
  exponent <- col_num(records, "pvalue_exponent")
  p_value <- col_num(records, "p_value")
  rebuilt <- mantissa * 10^exponent
  p_value[is.na(p_value)] <- rebuilt[is.na(p_value)]
  # Built from the mantissa and exponent, so a p-value of 1e-5698 gives 5698
  # where -log10(p_value) would give Inf.
  neg_log10_p <- -(log10(mantissa) + exponent)
  fallback <- is.na(neg_log10_p) & !is.na(p_value) & p_value > 0
  neg_log10_p[fallback] <- -log10(p_value[fallback])

  # The odds ratio is a number in or_per_copy_num and a string in or_value.
  odds_ratio <- col_num(records, "or_per_copy_num")
  or_text <- suppressWarnings(as.numeric(gwas_known(col_chr(
    records,
    "or_value"
  ))))
  odds_ratio[is.na(odds_ratio)] <- or_text[is.na(odds_ratio)]

  # The spec's split beta fields win when present. The live API sends only the
  # beta string.
  split <- gwas_split_beta(col_chr(records, "beta"))
  beta <- col_num(records, "beta_num")
  beta[is.na(beta)] <- split$beta[is.na(beta)]
  beta_unit <- gwas_known(col_chr(records, "beta_unit"))
  beta_unit[is.na(beta_unit)] <- split$unit[is.na(beta_unit)]
  beta_direction <- gwas_known(col_chr(records, "beta_direction"))
  beta_direction[is.na(beta_direction)] <- split$direction[is.na(
    beta_direction
  )]

  accession <- gwas_known(col_chr(records, "accession_id"))

  tibble::tibble(
    association_id = ids,
    rsid = gwas_join(records, "snp_allele", "rs_id"),
    risk_allele = gwas_risk_allele(records),
    risk_allele_frequency = suppressWarnings(as.numeric(gwas_known(col_chr(
      records,
      "risk_frequency"
    )))),
    p_value = p_value,
    neg_log10_p = neg_log10_p,
    p_value_context = gwas_known(col_chr(records, "pvalue_description")),
    odds_ratio = odds_ratio,
    beta = beta,
    beta_unit = beta_unit,
    beta_direction = beta_direction,
    ci_lower = col_num(records, "ci_lower"),
    ci_upper = col_num(records, "ci_upper"),
    ci_text = gwas_known(col_chr(records, "range")),
    trait = gwas_join(records, "reported_trait"),
    efo_id = gwas_join(records, "efo_traits", "efo_id"),
    efo_trait = gwas_join(records, "efo_traits", "efo_trait"),
    mapped_genes = gwas_join(records, "mapped_genes"),
    location = gwas_join(records, "locations"),
    study_accession = accession,
    pubmed_id = gwas_known(col_chr(records, "pubmed_id")),
    first_author = gwas_known(col_chr(records, "first_author")),
    source_url = ifelse(
      is.na(accession),
      NA_character_,
      paste0(GWAS_WEB, "/", accession)
    )
  )
}

#' GWAS Catalog associations for a variant or a gene
#'
#' The published genome-wide associations the NHGRI-EBI GWAS Catalog holds for
#' one variant, given as an rsID, or for one gene, given as a symbol. Each row
#' is one association: the trait, its ontology id, the p-value, the effect and
#' risk allele, and the study it comes from.
#'
#' Give `rsid` or `symbol`, not both. There are two arguments because some
#' gene symbols look like rsIDs: the Catalog maps variants to the gene `RS1`.
#' A gene is matched on the genes a variant maps
#' to, or its nearest upstream and downstream genes, as on the Catalog's
#' website. The symbol has to match whole: `"NF"` does not find NF1.
#'
#' The Catalog sends its associations in pages. They are asked for in order
#' of p-value, strongest first, and every page is read up to `max_pages`.
#' When `max_pages` stops the paging early, the result stays `ok` and holds
#' the strongest associations, and `detail` gives the number read and the
#' total. If a later page fails, the call returns that page's failing
#' envelope and no table.
#'
#' The Catalog takes a top association when its p-value is below 1e-5, so not
#' every row reaches the usual genome-wide line of 5e-8. Nothing is filtered:
#' filter on `p_value` or `neg_log10_p`.
#'
#' @section Rate limit:
#' The GWAS Catalog allows up to 100 requests a minute and 15 a second from
#' one IP address, and answers HTTP 429 above either. The default `throttle`
#' stays under both: bursts of up to 10 requests, then one a second. Pass
#' `throttle = NULL` to turn it off.
#'
#' @section Terms of use:
#' The GWAS Catalog and its contents are available under the general Terms of
#' Use for EMBL-EBI Services, <https://www.ebi.ac.uk/about/terms-of-use/>. The
#' Catalog asks users to cite its latest NAR update paper, given under
#' References.
#'
#' @param rsid One rsID, for example `"rs7903146"`. Case does not matter. A
#'   value that is not `rs` followed by digits gives `no_data` without a
#'   request, because the Catalog answers a bare number with an empty page.
#' @param symbol One gene symbol, for example `"NF1"`. Case does not matter.
#' @param page_size Associations per page, from 1 to 500, the API's maximum.
#'   A large page is slow: 100 records can take about 90 seconds.
#' @param max_pages The most pages to read, which caps the number of requests.
#' @param throttle A throttle spec, see [biohttp::req_defaults()]. Defaults to
#'   a bucket that keeps to the documented limits. `NULL` turns it off.
#' @param timeout Seconds to wait for one page. Defaults to 60, against 15 in
#'   biohttp, because a page of 20 records can take more than 30 seconds.
#' @param ... Passed to [biohttp::get_json()] and [biohttp::get_json_many()],
#'   for example `max_tries`.
#'
#' @return A biohttp envelope whose `data` is the tibble described in
#'   [gwas_parse_associations()], strongest association first. `no_data` when
#'   the Catalog has no association for the variant or gene, or when no usable
#'   rsID or symbol was given.
#'
#' @references
#' Cerezo et al. (2025). The NHGRI-EBI GWAS Catalog: standards for
#' reusability, sustainability and diversity. Nucleic Acids Research 53(D1),
#' D998-D1005. \doi{10.1093/nar/gkae1070}
#'
#' Service documentation:
#' <https://www.ebi.ac.uk/gwas/docs/programmatic-access/rest-api/>
#'
#' @examples
#' \donttest{
#' biohttp::body_or_null(gwas_associations(rsid = "rs7903146", max_pages = 1))
#' biohttp::body_or_null(gwas_associations(symbol = "NF1", max_pages = 1))
#' }
#'
#' @export
gwas_associations <- function(
  rsid = NULL,
  symbol = NULL,
  page_size = 25,
  max_pages = 8,
  throttle = GWAS_THROTTLE,
  timeout = 60,
  ...
) {
  check_one_value(rsid, substitute(rsid), "rsid", "Call this once per variant.")
  check_one_value(
    symbol,
    substitute(symbol),
    "symbol",
    "Call this once per gene."
  )
  if (!biohttp::is_blank(rsid) && !biohttp::is_blank(symbol)) {
    stop("give `rsid` or `symbol`, not both", call. = FALSE)
  }
  if (
    !is.numeric(page_size) ||
      length(page_size) != 1 ||
      is.na(page_size) ||
      page_size < 1 ||
      page_size > GWAS_PAGE_MAX ||
      page_size != round(page_size)
  ) {
    stop(
      "page_size has to be a whole number from 1 to ",
      GWAS_PAGE_MAX,
      ", the largest page the GWAS Catalog sends",
      call. = FALSE
    )
  }
  if (
    !is.numeric(max_pages) ||
      length(max_pages) != 1 ||
      is.na(max_pages) ||
      max_pages < 1
  ) {
    stop("max_pages has to be 1 or more", call. = FALSE)
  }

  if (!biohttp::is_blank(rsid)) {
    id <- tolower(trimws(as.character(rsid)))
    # The Catalog answers rs_id=7412 with an empty page, so a value without
    # the prefix would come back as "no associations" instead of a mistake.
    if (!grepl("^rs[0-9]+$", id)) {
      return(biohttp::status_no_data(
        source = "GWAS Catalog",
        detail = paste0(
          "an rsID such as rs7903146 is required; ",
          "the GWAS Catalog finds nothing for a bare number"
        )
      ))
    }
    wanted <- list(rs_id = id)
    label <- id
  } else {
    cleaned <- clean_symbol(symbol)
    if (is.null(cleaned)) {
      return(biohttp::status_no_data(
        source = "GWAS Catalog",
        detail = "no usable rsID or gene symbol was supplied"
      ))
    }
    wanted <- list(mapped_gene = cleaned)
    label <- cleaned
  }

  query_for <- function(page) {
    c(
      wanted,
      list(
        # Without a sort the newest associations come first, so a capped read
        # would keep those instead of the strongest.
        sort = "p_value",
        direction = "asc",
        size = as.integer(page_size),
        # Pages are zero-based.
        page = as.integer(page)
      )
    )
  }
  res <- biohttp::get_json(
    GWAS_URL,
    path = "associations",
    query = query_for(0L),
    source = "GWAS Catalog",
    timeout = timeout,
    throttle = throttle,
    ...
  )
  if (!isTRUE(res$ok)) {
    return(res)
  }
  # The first page gives the page count in page$totalPages, and the rest are
  # fetched together.
  page_info <- biohttp::pluck_at(res$data, "page")
  pages <- num_at(page_info, "totalPages")
  pages <- if (is.na(pages)) 1L else as.integer(pages)
  last <- as.integer(min(pages, max_pages))
  bodies <- list(res$data)
  if (last > 1L) {
    rest <- biohttp::get_json_many(
      GWAS_URL,
      path = "associations",
      queries = lapply(seq(1L, last - 1L), query_for),
      source = "GWAS Catalog",
      timeout = timeout,
      throttle = throttle,
      ...
    )
    failed <- Filter(function(page) !isTRUE(page$ok), rest)
    if (length(failed) > 0) {
      return(failed[[1]])
    }
    bodies <- c(bodies, lapply(rest, function(page) page$data))
  }
  records <- unlist(
    lapply(bodies, function(body) {
      biohttp::pluck_at(body, "_embedded", "associations")
    }),
    recursive = FALSE,
    use.names = FALSE
  )
  parsed <- gwas_parse_associations(list(
    `_embedded` = list(
      associations = records
    )
  ))
  if (is.null(parsed)) {
    return(biohttp::status_no_data(
      source = "GWAS Catalog",
      http = res$http,
      detail = paste0("the GWAS Catalog has no associations for ", label)
    ))
  }
  # When max_pages stops the paging early, the result stays ok and `detail`
  # gives the number read.
  detail <- NULL
  if (pages > last) {
    total <- num_at(page_info, "totalElements")
    detail <- paste0(
      "read ",
      nrow(parsed),
      if (is.na(total)) "" else paste0(" of ", total),
      " associations, the strongest by p-value, because max_pages = ",
      max_pages,
      " stopped the paging. Raise max_pages to read the rest."
    )
  }
  biohttp::envelope(
    "ok",
    data = parsed,
    source = "GWAS Catalog",
    http = res$http,
    detail = detail
  )
}
