# Knit the articles against the live services and keep the output.
#
# Every article calls real web services. Running them during a site build
# would make the build depend on 36 services being up, and on CRAN they would
# not run at all. So each article is written as `<name>.Rmd.orig`, knitted
# here once, and the knitted `<name>.Rmd` is committed. pkgdown renders that
# file as it is, with the output already in it, and makes no requests.
#
# Run from pkg-r/ after a change to an article or to a client it calls:
#
#   Rscript vignettes/articles/precompute.R
#
# Then read the diff of each .Rmd. A service that changed its answer shows up
# there, and the prose around that output may need to change with it.

devtools::load_all(quiet = TRUE)

# error = FALSE stops the knit at the first error. knitr still writes what it
# has so far, so each article is knitted into a temporary file and moved into
# place only when the knit finished.
# message = FALSE keeps httr2's "Waiting for retry backoff" bars out of the
# output.
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  error = FALSE,
  message = FALSE
)
options(width = 90, pillar.width = 90, pillar.min_title_chars = 12)

dir <- file.path("vignettes", "articles")
sources <- list.files(dir, pattern = "\\.Rmd\\.orig$", full.names = TRUE)

# Names on the command line knit only those articles:
#   Rscript vignettes/articles/precompute.R gene-list large-jobs
only <- commandArgs(trailingOnly = TRUE)
if (length(only) > 0) {
  sources <- sources[sub("\\.Rmd\\.orig$", "", basename(sources)) %in% only]
}

failed <- character()
for (src in sources) {
  out <- sub("\\.orig$", "", src)
  message("Knitting ", basename(src))
  # Each article starts with closed circuit breakers, so an outage met by one
  # article does not turn into skipped calls in the next.
  biohttp::breaker_reset()
  tmp <- paste0(out, ".tmp")
  ok <- tryCatch(
    {
      knitr::knit(src, tmp, quiet = TRUE, envir = new.env())
      # Printed tibbles end some lines in spaces, and Windows writes CRLF.
      # The repository's hooks allow neither, so both go here.
      lines <- sub("[[:space:]]+$", "", readLines(tmp, encoding = "UTF-8"))
      con <- file(out, open = "wb")
      writeLines(lines, con, sep = "\n", useBytes = TRUE)
      close(con)
      TRUE
    },
    error = function(e) {
      message("  failed: ", conditionMessage(e))
      FALSE
    },
    finally = unlink(tmp)
  )
  if (!ok) {
    failed <- c(failed, basename(src))
  }
}
if (length(failed) > 0) {
  stop("Not knitted, the last good copy is kept: ", toString(failed))
}
