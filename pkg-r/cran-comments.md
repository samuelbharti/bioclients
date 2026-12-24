# cran-comments

## Submission

This is an update from 0.2.0 to 0.2.1. It fixes bugs and adds no client.

It comes soon after 0.2.0, which was published on 2026-12-15, because 0.2.0
returns wrong results in several clients. Two examples: Reactome removed its
HGNC cross-references, so `reactome_pathways()` finds no pathway for any gene,
and `clinvar_classification()` can return the record of another variant for an
SPDI. A run of every client against its live service found these, and this
release fixes all of them. `NEWS.md` lists every change by service.

No exported function was added, removed or renamed. No column was renamed,
removed or moved: a new column is the last one of its table. Five functions
gain an argument, and each default keeps the result of 0.2.0: `assembly` in
`vep_variants()` and `vep_variants_all()`, `max_pages` in
`monarch_associations()`, `strict` in `string_partners()` and
`string_network()`, `sort` in `europepmc_search()`, and `complexes` in
`omnipath_interactions()`.

bioclients imports biohttp, which is on CRAN at 0.2.0. `DESCRIPTION` now asks
for `biohttp (>= 0.2.0)`. It asked for 0.1.2 before. The tests and the check
below used the CRAN build of biohttp.

## R CMD check results

`R CMD check --as-cran --run-donttest`, with the incoming and remote checks
on: 0 errors | 0 warnings | 3 NOTEs

* Possibly invalid URLs. <https://panelapp.genomicsengland.co.uk/> answers R's
  curl client with HTTP 202. The site is behind Cloudflare, and the curl
  command-line tool gets HTTP 200 from it. The same URL was in 0.2.0.
  <https://ror.org/03wc8by49> answered HTTP 429, too many requests, so the check
  also listed that ROR ID as possibly invalid. The ROR API lists 03wc8by49 as
  Posit, and the record is active.
* Examples with an elapsed time over 5 seconds. There were 2, at 8.1 and 8.9
  seconds. Each one used at most 0.08 seconds of CPU time. The rest is the wait
  for the service.
* A file named `''NULL''` in the check directory. It appears only in the local
  run on Windows. The GitHub Actions checks, Windows included, do not show it.

Every example that calls a service is in `\donttest{}`. The services are public
and need no key. A client never stops with an error when a service fails. It
returns a value that says what happened, so with no network an example prints
`NULL`, with no error and no warning. The examples write nothing to the user's
filespace, because biohttp's disk cache is off unless the user turns it on.

## Reverse dependencies

There are no reverse dependencies on CRAN.

## Test environments

* Local: Windows 11, R 4.6.1, x86_64
* GitHub Actions: ubuntu-latest (R-devel, R-release, R-oldrel-1),
  windows-latest (R-release) and macos-latest (R-release), plus a job that
  installs only the hard dependencies and runs the tests with no `Suggests`
  package present

## Tests

The tests make no network calls. Parsers run on stored responses, and clients
run on `httr2::local_mocked_responses()`. One file,
`tests/testthat/test-live.R`, calls the real services. It is skipped on CRAN,
when offline, and when the `BIOCLIENTS_LIVE` environment variable is not set.
Only a weekly job on GitHub sets it.
