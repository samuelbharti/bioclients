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
# `sort` takes one key. Under sort=p_value the Catalog orders associations
# with equal p-values differently from page to page: one of them comes back
# on two neighbouring pages and another is on no page. The same pages come
# back when asked again, so asking again does not find the missing one. Read
# on 2026-12-23 in pages of 25, rs7412 had 9 of its 1185 associations on no
# page, and rs429358 in pages of 50 had 4 of 1468. Without `sort` the
# associations come by association id, newest first, the pages hold each one
# once, and the total is the same. So a read of every association asks for
# the pages with no sort and orders the rows itself, and only a read that
# `max_pages` cuts short keeps the Catalog's sort.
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

# One field from every element of an array inside a record, one value for each
# element, in order. `key` picks a field from each element of an array of
# objects; without it the array holds strings. A missing or blank value is NA
# in its place, so two fields read from the same array line up by position.
gwas_items <- function(rec, field, key = NULL) {
  items <- biohttp::pluck_at(rec, field)
  if (length(items) == 0) {
    return(character())
  }
  values <- vapply(
    items,
    function(item) {
      value <- if (is.null(key)) item else biohttp::pluck_at(item, key)
      if (length(value) == 0) NA_character_ else as.character(value)[[1]]
    },
    character(1),
    USE.NAMES = FALSE
  )
  values <- trimws(values)
  values[!is.na(values) & !nzchar(values)] <- NA_character_
  values
}

# Join one field of an array inside each record, "; " between values, NA when
# no value is known. Without `fill`, a missing value is dropped. With `fill`, a
# missing value is written as `fill` in its place, which keeps the column in
# step with another column read from the same array.
gwas_join <- function(records, field, key = NULL, fill = NULL) {
  vapply(
    records,
    function(rec) {
      values <- gwas_items(rec, field, key)
      known <- !is.na(values)
      if (!any(known)) {
        return(NA_character_)
      }
      if (is.null(fill)) {
        values <- values[known]
      } else {
        values[!known] <- fill
      }
      paste(values, collapse = "; ")
    },
    character(1)
  )
}

# The risk allele of each record, read from the same snp_allele elements as
# `rsid`, so the nth allele belongs to the nth SNP. A record whose every
# allele is unknown has none. In a haplotype, an unknown allele among known
# ones is written "?", as the Catalog writes it.
gwas_risk_allele <- function(records) {
  vapply(
    records,
    function(rec) {
      values <- gwas_known(gwas_items(rec, "snp_allele", "effect_allele"))
      if (all(is.na(values))) {
        return(NA_character_)
      }
      values[is.na(values)] <- "?"
      paste(values, collapse = "; ")
    },
    character(1)
  )
}

# A numeric field of each record. The Catalog's not-known marks, such as "NR",
# and any other text that is not a number give NA, with no warning.
gwas_num <- function(records, key) {
  vapply(
    records,
    function(rec) {
      value <- biohttp::pluck_at(rec, key)
      if (length(value) == 0) {
        return(NA_real_)
      }
      value <- value[[1]]
      if (is.numeric(value)) {
        return(as.numeric(value))
      }
      suppressWarnings(as.numeric(gwas_known(value)))[1]
    },
    numeric(1)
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

# TRUE when a page links to a following one in `_links.next`.
gwas_has_next <- function(body) {
  !biohttp::is_blank(biohttp::pluck_at(body, "_links", "next", "href"))
}

# The envelope for a page after page 0 that failed. See later_page_failure().
gwas_page_failed <- function(res, page, label) {
  later_page_failure(
    res,
    "GWAS Catalog",
    paste0("the GWAS Catalog's answer to page=", page, " for ", label)
  )
}

# Check that the pages read fit together, and return an error envelope when
# they do not, or NULL when they do. `bodies` holds the pages from page 0 on,
# and `not_last` is TRUE for each page that the Catalog follows with another.
#
# Every page's page.totalElements has to match the first one read: page 0, or
# `total` when the first request is not among `bodies`. A different count
# means a new Catalog release came out between the requests, and the rows of
# the two releases do not line up. Each page has to hold `size` records, or,
# for the Catalog's last page, what is left of totalElements. A page with
# fewer would make the table short.
gwas_check_pages <- function(bodies, not_last, size, label, http, total = NA) {
  totals <- vapply(
    bodies,
    function(body) num_at(biohttp::pluck_at(body, "page"), "totalElements"),
    numeric(1)
  )
  counts <- vapply(
    bodies,
    function(body) {
      length(biohttp::pluck_at(body, "_embedded", "associations"))
    },
    integer(1)
  )
  if (is.na(total)) {
    total <- totals[[1]]
  }
  moved <- which(!is.na(total) & !is.na(totals) & totals != total)
  if (length(moved) > 0) {
    return(biohttp::status_error(
      source = "GWAS Catalog",
      http = http,
      detail = paste0(
        "the GWAS Catalog's answer to page=",
        moved[[1]] - 1L,
        " for ",
        label,
        " counts ",
        totals[[moved[[1]]]],
        " associations where the first page read counts ",
        total,
        ". The pages come from different Catalog releases. Run ",
        "biohttp::cache_reset() and ask again."
      )
    ))
  }
  want <- ifelse(not_last, size, 0L)
  if (!is.na(total)) {
    before <- (seq_along(bodies) - 1L) * size
    want <- pmax(want, pmin(size, pmax(0, total - before)))
  }
  # A page after page 0 is only read because page 0 said more follow, so an
  # empty one, such as the {} the Catalog sends past the end, is short too.
  want[-1] <- pmax(want[-1], 1L)
  short <- which(counts < want)
  if (length(short) > 0) {
    page <- short[[1]]
    return(biohttp::status_error(
      source = "GWAS Catalog",
      http = http,
      detail = paste0(
        "the GWAS Catalog's answer to page=",
        page - 1L,
        " for ",
        label,
        " came back short: ",
        counts[[page]],
        " associations where ",
        want[[page]],
        " were expected"
      )
    ))
  }
  NULL
}

#' Turn a GWAS Catalog associations page into a table
#'
#' Needs no network. Reads the `_embedded.associations` array that the live v2
#' API sends, one row per association, in the order the API listed them.
#'
#' P-values below the range of a double arrive as `0` in `p_value`, so
#' `neg_log10_p` is computed from the mantissa and exponent the Catalog keeps,
#' and stays finite. A mantissa of 0 gives `NA`. The Catalog's marks for a
#' value that is not known, `"?"` for a risk allele and `"NR"` for a number,
#' a frequency or an interval, become `NA`.
#'
#' @param body A parsed GWAS Catalog v2 `associations` response.
#'
#' @return A tibble with one row per association and these columns:
#'   `association_id`; `rsid`; `risk_allele`, `NA` when the Catalog writes
#'   `"?"` for every allele; `risk_allele_frequency`; `p_value`, which is `0`
#'   when the p-value is below the range of a double; `neg_log10_p`, minus the
#'   base-10 log of the p-value, from its mantissa and exponent;
#'   `p_value_context`, such as a subgroup; `odds_ratio`; `beta`, the size of
#'   the effect with no sign, so `"0.3 unit decrease"` gives a `beta` of `0.3`
#'   and a `beta_direction` of `"decrease"`; `beta_unit`; `beta_direction`,
#'   `"increase"` or `"decrease"`, which gives the sign of `beta`; `ci_lower`;
#'   `ci_upper`; `ci_text`, the interval as reported; `trait`, the trait as
#'   the paper reported it; `efo_id` and `efo_trait`, the ontology terms the
#'   Catalog maps the trait to; `mapped_genes`; `location`, chromosome and
#'   position; `study_accession`, the GCST accession; `pubmed_id`;
#'   `first_author`; and `source_url`, the study page.
#'
#'   A field with several values, such as two traits or the SNPs of a
#'   haplotype, is joined with `"; "`. `rsid` and `risk_allele` come from the
#'   same list of SNPs, and `efo_id` and `efo_trait` from the same list of
#'   terms, so the nth value of one belongs with the nth value of the other. A
#'   value the Catalog left out keeps its place as `NA` in the text, or as
#'   `"?"` for a risk allele.
#'
#'   `location` and `mapped_genes` do not pair with `rsid` in that way. On a
#'   row with several SNPs the Catalog lists the locations and the genes in
#'   an order of its own, and can send more genes than SNPs, so the nth
#'   location or gene is not that of the nth SNP. The response does not say
#'   which location or gene belongs to which SNP.
#'
#'   `NULL` when there are no associations.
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

  mantissa <- gwas_num(records, "pvalue_mantissa")
  # A mantissa of 0 or below is no p-value: log10() of it gives -Inf or NaN.
  mantissa[!is.na(mantissa) & mantissa <= 0] <- NA_real_
  exponent <- gwas_num(records, "pvalue_exponent")
  p_value <- gwas_num(records, "p_value")
  rebuilt <- mantissa * 10^exponent
  p_value[is.na(p_value)] <- rebuilt[is.na(p_value)]
  # Built from the mantissa and exponent, so a p-value of 1e-5698 gives 5698
  # where -log10(p_value) would give Inf.
  neg_log10_p <- -(log10(mantissa) + exponent)
  fallback <- is.na(neg_log10_p) & !is.na(p_value) & p_value > 0
  neg_log10_p[fallback] <- -log10(p_value[fallback])

  # The odds ratio is a number in or_per_copy_num and a string in or_value.
  odds_ratio <- gwas_num(records, "or_per_copy_num")
  or_text <- gwas_num(records, "or_value")
  odds_ratio[is.na(odds_ratio)] <- or_text[is.na(odds_ratio)]

  # The spec's split beta fields win when present. The live API sends only the
  # beta string.
  split <- gwas_split_beta(col_chr(records, "beta"))
  beta <- gwas_num(records, "beta_num")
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
    # rsid and risk_allele are read from the same snp_allele elements, and
    # efo_id and efo_trait from the same efo_traits elements. A value left out
    # keeps its place, as "NA" or "?", so the nth values belong together.
    rsid = gwas_join(records, "snp_allele", "rs_id", fill = "NA"),
    risk_allele = gwas_risk_allele(records),
    risk_allele_frequency = gwas_num(records, "risk_frequency"),
    p_value = p_value,
    neg_log10_p = neg_log10_p,
    p_value_context = gwas_known(col_chr(records, "pvalue_description")),
    odds_ratio = odds_ratio,
    beta = beta,
    beta_unit = beta_unit,
    beta_direction = beta_direction,
    ci_lower = gwas_num(records, "ci_lower"),
    ci_upper = gwas_num(records, "ci_upper"),
    ci_text = gwas_known(col_chr(records, "range")),
    trait = gwas_join(records, "reported_trait"),
    efo_id = gwas_join(records, "efo_traits", "efo_id", fill = "NA"),
    efo_trait = gwas_join(records, "efo_traits", "efo_trait", fill = "NA"),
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
#' The Catalog sends its associations in pages, and the rows come back in
#' order of p-value, strongest first. The first page is asked for in that
#' order and says how many pages there are. When they all fit in `max_pages`,
#' every page is read in the Catalog's own order, which costs one more
#' request, and the rows are put in order of `neg_log10_p` here. When
#' `max_pages` stops the paging early, the pages are read in order of
#' p-value, the result stays `ok` and holds the strongest associations, and
#' `detail` gives the number read and the total. When the first page gives no
#' page count, the pages are read one at a time in order of p-value for as
#' long as each one links to the next. The Catalog sends the count today, so
#' this is a fallback.
#'
#' The Catalog sorts on the p-value alone, and it can put an association on
#' two pages when others have the same p-value, with one of the others on no
#' page. Asking again returns the same pages. A read of every association
#' does not use the Catalog's sort for this reason, and it holds all of them.
#' In a read that `max_pages` stopped, the pages are in order of p-value, so
#' a repeated association is kept once and `detail` says how many
#' associations with a tied p-value may be missing from the table. The same
#' holds for a read with no page count when the Catalog sends no total of
#' its associations either.
#'
#' If a later page fails, the call returns an envelope with that page's
#' status and no table. A later page that answers HTTP 404 gives an `error`,
#' because the first page had associations. A page with fewer associations
#' than the page count promises is an `error` too, and so is a page whose
#' total differs from the first page's, which means a new Catalog release
#' came out during the read. Every page after the first has to hold at least
#' one association. In a read of every association that the Catalog gives a
#' total for, with or without a page count, a repeat is kept once and
#' `detail` says so when the table still holds as many associations as the
#' Catalog counts, and the call returns an `error` when it holds fewer.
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
#' @param max_pages The most pages to read, a whole number of 1 or more, which
#'   caps the number of requests. A read of every association that takes
#'   more than one page makes one request more than it has pages.
#' @param throttle A throttle spec, see [biohttp::req_defaults()]. Defaults to
#'   a bucket that keeps to the documented limits. `NULL` turns it off.
#' @param timeout Seconds to wait for one page. Defaults to 60, against 15 in
#'   biohttp, because a page of 20 records can take more than 30 seconds.
#' @param max_active The most pages after the first to request at once, passed
#'   to [biohttp::get_json_many()]. `throttle` still applies to them.
#' @param ... Passed to both [biohttp::get_json()] and
#'   [biohttp::get_json_many()], so only an argument both take, such as
#'   `max_tries` or `headers`.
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
  max_active = 6,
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
      !is.finite(max_pages) ||
      max_pages < 1 ||
      max_pages != round(max_pages)
  ) {
    stop("max_pages has to be a whole number, 1 or more", call. = FALSE)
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

  query_for <- function(page, sorted = TRUE) {
    c(
      wanted,
      # Without a sort the newest associations come first, so a capped read
      # would keep those instead of the strongest.
      if (sorted) list(sort = "p_value", direction = "asc"),
      list(
        size = as.integer(page_size),
        # Pages are zero-based.
        page = as.integer(page)
      )
    )
  }
  get_page <- function(page) {
    biohttp::get_json(
      GWAS_URL,
      path = "associations",
      query = query_for(page),
      source = "GWAS Catalog",
      timeout = timeout,
      throttle = throttle,
      ...
    )
  }
  res <- get_page(0L)
  if (!isTRUE(res$ok)) {
    return(res)
  }
  page_info <- biohttp::pluck_at(res$data, "page")
  pages <- num_at(page_info, "totalPages")
  first_total <- num_at(page_info, "totalElements")
  bodies <- list(res$data)
  # TRUE while the rows are in the order the Catalog's sort gave them.
  server_sorted <- TRUE
  # TRUE when the first page gives no page count.
  uncounted <- is.na(pages)
  # TRUE when it gives no total either, so nothing says how many associations
  # a full table holds.
  no_total <- uncounted && is.na(first_total)
  if (!is.na(pages)) {
    # The first page gives the page count in page$totalPages, and the rest are
    # fetched together.
    pages <- as.integer(pages)
    last <- as.integer(min(pages, max_pages))
    capped <- pages > last
    if (last > 1L) {
      # When every page fits, all of them are read with no sort, page 0
      # again too, because the sorted pages can repeat one association and
      # leave out another where p-values tie. A capped read keeps the sort,
      # since it is there to hold the strongest associations.
      server_sorted <- capped
      first <- if (capped) 1L else 0L
      rest <- biohttp::get_json_many(
        GWAS_URL,
        path = "associations",
        queries = lapply(seq(first, last - 1L), query_for, sorted = capped),
        source = "GWAS Catalog",
        timeout = timeout,
        throttle = throttle,
        max_active = max_active,
        ...
      )
      for (i in seq_along(rest)) {
        if (!isTRUE(rest[[i]]$ok)) {
          return(gwas_page_failed(rest[[i]], first + i - 1L, label))
        }
      }
      later <- lapply(rest, function(page) page$data)
      bodies <- if (capped) c(bodies, later) else later
    }
    not_last <- seq_along(bodies) < pages
  } else {
    # Without a page count, each page's _links.next says whether another one
    # follows, so the pages are read one at a time. The request is built from
    # the page number, not from the link, so it stays on GWAS_URL.
    while (
      gwas_has_next(bodies[[length(bodies)]]) && length(bodies) < max_pages
    ) {
      more <- get_page(length(bodies))
      if (!isTRUE(more$ok)) {
        return(gwas_page_failed(more, length(bodies), label))
      }
      bodies <- c(bodies, list(more$data))
    }
    capped <- gwas_has_next(bodies[[length(bodies)]])
    not_last <- vapply(bodies, gwas_has_next, logical(1))
  }
  problem <- gwas_check_pages(
    bodies,
    not_last,
    as.integer(page_size),
    label,
    res$http,
    total = first_total
  )
  if (!is.null(problem)) {
    return(problem)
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
  # An association can come back on two pages. Every page is full by now, so
  # in a read of every association a repeat took the place of a row that was
  # never read, unless the table still holds as many as the Catalog counts.
  # A capped read, and a read with no page count, come page by page in order
  # of p-value, where a tie at a page edge repeats one association. In a
  # capped read, and in a read with no page count and no total, a repeat is
  # dropped and `detail` says what may be missing. A read with no page count
  # that has a total is checked against it, as any read of every association.
  repeated <- duplicated(parsed$association_id)
  parsed <- parsed[!repeated, , drop = FALSE]
  tie_note <- paste0(
    sum(repeated),
    " association(s) came back twice and each is kept once. The ",
    "Catalog orders equal p-values differently from page to page, so ",
    "up to ",
    sum(repeated),
    " association(s) with a p-value tied at a page edge may be missing."
  )
  if (any(repeated) && !capped && !no_total) {
    if (is.na(first_total) || nrow(parsed) < first_total) {
      return(biohttp::status_error(
        source = "GWAS Catalog",
        http = res$http,
        detail = paste0(
          "the GWAS Catalog sent ",
          sum(repeated),
          " association(s) for ",
          label,
          " twice, and ",
          if (is.na(first_total)) {
            "it gave no count to check the rest against"
          } else {
            paste0(
              "the ",
              nrow(parsed),
              " read are fewer than the ",
              first_total,
              " it counts"
            )
          },
          ", so some were not read."
        )
      ))
    }
  }
  if (!server_sorted) {
    # Strongest first. Equal values, and rows with no p-value at the end,
    # keep the order the Catalog listed them in.
    parsed <- parsed[
      order(-parsed$neg_log10_p, seq_len(nrow(parsed))),
      ,
      drop = FALSE
    ]
  }
  notes <- character()
  # When max_pages stops the paging early, the result stays ok and `detail`
  # gives the number read.
  if (capped) {
    notes <- c(
      notes,
      paste0(
        "read ",
        nrow(parsed),
        if (is.na(first_total)) "" else paste0(" of ", first_total),
        " associations, the strongest by p-value, because max_pages = ",
        max_pages,
        " stopped the paging. Raise max_pages to read the rest."
      )
    )
    if (any(repeated)) {
      notes <- c(
        notes,
        tie_note,
        if (!uncounted) "A read of every association holds them."
      )
    }
  } else if (any(repeated) && no_total) {
    notes <- c(
      notes,
      tie_note,
      "The Catalog sent no count of its associations to check the table against."
    )
  } else if (any(repeated)) {
    notes <- c(
      notes,
      paste0(
        "the Catalog listed ",
        sum(repeated),
        " association(s) twice, and each is kept once."
      )
    )
  }
  detail <- if (length(notes) > 0) paste(notes, collapse = " ") else NULL
  biohttp::envelope(
    "ok",
    data = parsed,
    source = "GWAS Catalog",
    http = res$http,
    detail = detail
  )
}
