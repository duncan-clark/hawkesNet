# Shared hourly replay helpers.
ns <- asNamespace("hawkesNet")
epoch <- as.Date("2019-01-01")
epoch_seconds <- as.numeric(as.POSIXct(epoch, tz = "UTC"))

graph_snapshot <- function(snapshots, date, publications) {
  read_snapshot <- function(kind) {
    path <- file.path(snapshots, paste0(date, "_", kind, ".csv.gz"))
    if (!file.exists(path)) stop("Missing graph snapshot: ", path)
    read.csv(path, stringsAsFactors = FALSE)
  }
  nodes <- read_snapshot("nodes")$node
  edges <- read_snapshot("edges")
  first_pub <- publications$epoch[match(nodes, publications$name)]
  state <- list(names = nodes, birth = (floor(first_pub / 3600) * 3600 - epoch_seconds) / 86400,
                clock = (first_pub - epoch_seconds) / 86400,
                edges = cbind(match(edges$source, nodes) - 1L, match(edges$target, nodes) - 1L))
  stopifnot(!anyNA(first_pub), !anyNA(state$edges))
  state
}

save_replay <- function(value, path, compress = TRUE) {
  staged <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(staged))
  saveRDS(value, staged, compress = compress)
  if (!file.rename(staged, path)) stop("Could not save ", path)
}

hourly_people <- function(path) {
  ns$.cran_people_for_bins(ns$.cran_validate_people(readRDS(path)), 3600L)
}

family <- function(line) sub("@[^@]+$", "", line)
