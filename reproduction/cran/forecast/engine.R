# Compile the paper forecast kernels against this checkout's graph source.
paper_engine <- function(directory, output, scheduled = FALSE) {
  graph <- file.path(directory, "../../../src/cran_graph.cpp")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  patched <- tempfile("paper-graph-", tmpdir = output, fileext = ".cpp")
  on.exit(unlink(patched))
  patch <- file.path(directory, if (scheduled) "scheduled-graph.patch" else "joint-graph.patch")
  status <- system2("patch", c("-s", "-o", shQuote(patched), shQuote(graph)), stdin = patch)
  if (status != 0L) stop("The paper forecast patch must be applied to the matching checkout")
  code <- readLines(patched)
  if (scheduled) code <- c(code, readLines(file.path(directory, "conditional.cpp")))
  native <- new.env()
  Rcpp::sourceCpp(code = paste(code, collapse = "\n"), cacheDir = output, env = native)
  native
}
