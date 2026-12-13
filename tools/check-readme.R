# Run from the source checkout after installing the package.
# Rscript --vanilla tools/check-readme.R
lines <- readLines("README.md", encoding = "UTF-8")
# Skip the installation block. Run the four examples independently.
starts <- which(lines == "```r")[-1L] + 1L
stopifnot(length(starts) == 4L, all(lines[starts] == "library(hawkesNet)"))
run_example <- function(start) {
  end <- min(which(lines == "```" & seq_along(lines) > start))
  message("Running README.md line ", start)
  example <- new.env(parent = globalenv())
  eval(parse(text = lines[start:(end - 1L)]), envir = example)
  example
}

sim <- run_example(starts[1])
stopifnot(sim$fit$convergence == 0, !length(sim$fit$boundary),
          is.finite(sim$fit$loglik), all(is.finite(sim$fit$standard_errors)))
obs <- run_example(starts[2])
stopifnot(abs(obs$score$loglik + 11.78) < 0.005)
pair <- run_example(starts[3])
prob <- exp(logprob_update(pair$law, c("drop", "add")))
stopifnot(abs(prob - 0.147) < 0.0005)
cran <- run_example(starts[4])
stopifnot(nrow(cran$scores) == 2L, all(is.finite(cran$scores$total)),
          all(cran$scores$total == cran$scores$release + cran$scores$edits))

# Skip the estimation block, which requires the full study data.
guide <- readLines("inst/cran/README.md", encoding = "UTF-8")
examples <- which(guide == "~~~r")
stopifnot(length(examples) == 5L)
demo <- new.env(parent = globalenv())
for (i in examples[c(1,2,4,5)]) {
  end <- min(which(guide == "~~~" & seq_along(guide) > i))
  eval(parse(text = guide[(i+1L):(end-1L)]), envir = demo)
}
stopifnot(is.list(demo$future), is.finite(loglik_cran_updates(demo$with_staff)))
stopifnot(length(demo$paths) == 16L, all(vapply(demo$paths, is.list, TRUE)))
