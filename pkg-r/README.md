# bioclients (R package) <img src="man/figures/logo.png" align="right" height="139" alt="bioclients logo" />

<!-- badges: start -->
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![CRAN status](https://www.r-pkg.org/badges/version/bioclients)](https://CRAN.R-project.org/package=bioclients)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/bioclients)](https://CRAN.R-project.org/package=bioclients)
[![r-universe](https://samuelbharti.r-universe.dev/badges/bioclients)](https://samuelbharti.r-universe.dev/bioclients)
[![R-CMD-check](https://github.com/samuelbharti/bioclients/actions/workflows/r.yml/badge.svg)](https://github.com/samuelbharti/bioclients/actions/workflows/r.yml)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21770870-1682D4)](https://doi.org/10.5281/zenodo.21770870)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/samuelbharti/bioclients/blob/main/LICENSE)
<!-- badges: end -->

bioclients looks up genes, variants and proteins from R. It calls gnomAD,
ClinVar, UniProt, Ensembl and 25 other databases in the same way, so you do not
have to write a client for each one.

Each database gets one client, split in two. One half makes the request. The
other turns the answer into a table, and that half needs no network at all, so
it is tested against a saved response.

Documentation is at <https://www.samuelbharti.com/bioclients/>.

## Installation

```r
install.packages("bioclients")
```

For the development version:

```r
pak::pak("samuelbharti/bioclients/pkg-r")
```

r-universe builds from `main` and serves prebuilt binaries, so it has fixes
before they reach CRAN:

```r
install.packages("bioclients", repos = "https://samuelbharti.r-universe.dev")
```

## Usage

Every call returns a `biohttp` envelope instead of raising, so you branch on
`res$status` and write no `tryCatch()` of your own.

```r
library(bioclients)

res <- mygene_gene("TP53")
res$status
#> [1] "ok"

biohttp::body_or_null(res)
#> # A tibble: 1 x 8
#>   symbol name              summary entrez ensembl_gene    uniprot hgnc  type_of_gene
#>   TP53   tumor protein p53 This g. 7157   ENSG00000141510 P04637  11998 protein-cod.
```

### Nothing found is an answer, not a fault

```r
mygene_gene("NOT_A_REAL_GENE")$status
#> [1] "no_data"
```

`no_data` means the source answered and had nothing. `error`, `timeout` and
`rate_limited` mean the source did not answer. Collapsing the two loses the
difference between "this gene has no published literature" and "Europe PMC is
down", which is the distinction the envelope exists to keep.

### A batch returns one row per input, in input order

```r
res <- mygene_genes(c("TP53", "NOT_A_GENE", "BRAF"))
biohttp::body_or_null(res)
#> # A tibble: 3 x 8
#>   symbol     entrez ...
#>   TP53       7157
#>   NOT_A_GENE NA        <- a row of NA, not a dropped row
#>   BRAF       673
```

A miss is a row of `NA` instead of a missing row, because a shorter table
silently shifts every row after it onto the wrong gene.

### The parser runs without a network

```r
body <- list(hits = list(list(
  symbol = "TP53", name = "tumor protein p53", entrezgene = 7157, HGNC = "11998"
)))
mygene_parse_hits(body, symbol = "TP53")
#> # A tibble: 1 x 8
#>   symbol entrez hgnc  ...
#>   TP53   7157   11998
```

Every client exports its parser separately, so a caller that already holds a
response body never has to make the request again, and every parser is tested
against a stored body instead of a live service.

## Articles

[Services by category](https://www.samuelbharti.com/bioclients/articles/services.html)
lists the 29 services grouped by the question they answer, with the identifier
each one takes. Worked examples, run against the live services:

- [Get started](https://www.samuelbharti.com/bioclients/articles/bioclients.html):
  the envelope, batch calls, identifiers and parsers.
- [Annotate a list of variants](https://www.samuelbharti.com/bioclients/articles/annotate-variants.html):
  Ensembl VEP, gnomAD and ClinVar in one table, one row per variant.
- [Profile a list of candidate genes](https://www.samuelbharti.com/bioclients/articles/gene-list.html):
  constraint, curated validity and disease association for each gene.
- [From a disease to a gene list](https://www.samuelbharti.com/bioclients/articles/disease-genes.html):
  what Open Targets, ClinGen and PanelApp each say about one disease.
- [Place a missense variant on the protein](https://www.samuelbharti.com/bioclients/articles/protein-context.html):
  domains, structures and other changes at one residue.
- [Large jobs](https://www.samuelbharti.com/bioclients/articles/large-jobs.html):
  failed requests, caching and rate limits.

## Known service quirks

Behaviour that cost real debugging time to establish is recorded as a comment at
the call site, pinned by a test, and collected in the
[changelog](https://www.samuelbharti.com/bioclients/news/).

## Contributing

See [`CONTRIBUTING.md`](https://github.com/samuelbharti/bioclients/blob/main/CONTRIBUTING.md).

## License

MIT. See [`LICENSE`](https://github.com/samuelbharti/bioclients/blob/main/LICENSE).
