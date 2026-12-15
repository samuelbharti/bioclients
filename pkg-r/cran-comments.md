# cran-comments

## Submission

This is an update from 0.1.1 to 0.2.0.

The release adds clients for seven more services: the GWAS Catalog, PubChem,
ClinicalTrials.gov, InterPro, g:Profiler, KEGG and OmniPath. It also fixes bugs
in the existing clients and adds three arguments to them: `allele`,
`chunk_size` and `max_pages`. No exported function was removed or renamed, and
no column was renamed. Some values change because they were wrong in 0.1.1.
For example, `clingen_alleles()` now gives the 1-based position. `NEWS.md`
lists every change.

KEGG allows academic use of its API only. The help pages of both KEGG clients
say so.

bioclients imports biohttp, which is on CRAN at 0.1.2. `DESCRIPTION` asks for
`biohttp (>= 0.1.2)`. The tests and the check below used the CRAN build of
biohttp.

## R CMD check results

`R CMD check --as-cran --run-donttest`, with the incoming and remote checks
on: 0 errors | 0 warnings | 3 NOTEs

* Possibly invalid URLs. <https://panelapp.genomicsengland.co.uk/> answers R's
  curl client with HTTP 202. The site is behind Cloudflare, and the curl
  command-line tool gets HTTP 200 from it. The same URL was in 0.1.1.
  <https://ror.org/03wc8by49> answered HTTP 429, too many requests, so the check
  also listed that ROR ID as possibly invalid. The ROR API lists 03wc8by49 as
  Posit, and the record is active.
* Examples with an elapsed time over 5 seconds. There were 10, from 5.5 to 15
  seconds. Each one used at most 0.15 seconds of CPU time. The rest is the wait
  for the service.
* A file named `''NULL''` in the check directory. It appears only in the local
  run, which also built the PDF manual. The GitHub Actions checks, Windows
  included, run with `--no-manual` and do not show it.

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
No CI job sets it.
