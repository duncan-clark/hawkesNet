# Build the observed hourly histories and 2025 forecast states.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || identical(args, "--help")) {
  cat("Usage: Rscript prepare.R HOURLY_CACHE PERSONNEL_RDS OUTPUT [SNAPSHOT_DIR]\n")
  quit(status = if (length(args)) 0L else 2L)
}
if (!length(args) %in% 3:4) stop("Supply the hourly cache, personnel RDS and output directory")
cache <- normalizePath(args[1L], mustWork = TRUE)
output <- args[3L]
snapshots <- if (length(args) == 4L) args[4L] else file.path(cache, "summaries")
dir.create(output, recursive = TRUE, showWarnings = FALSE)

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(script), "common.R"))
people <- hourly_people(args[2L])
publications <- ns$.cran_publications(cache)
records <- ns$.cran_records(cache, publications)
times <- vapply(records, `[[`, 0., "time")
# The history uses the recorded release classes and topology, independent of
# the calendar fitted separately for the clock model.
d <- ns$cran_timing_data(cache, release_types = TRUE, calendar = numeric())
stopifnot(length(d$times) == length(times), max(abs(d$times - times)) < 1e-8)
history <- lapply(seq_along(records), function(i) {
  use <- seq.int(d$tp[i] + 1L, d$tp[i + 1L])
  list(time = times[i], families = d$tu[use], summary = d$tz[use],
       release_class = d$release_class[use])
})

initial <- graph_snapshot(snapshots, "2024-12-31", publications)

people_at <- function(state, time, post_batch = FALSE) {
  bin <- as.integer(epoch_seconds / 600) + round(time * 144) + as.integer(post_batch)
  ns$.cran_people_at(state, people, bin)
}
save_replay(records, file.path(output, "records.rds"))
save_replay(history, file.path(output, "history.rds"))

start <- as.numeric(as.Date("2025-01-01") - epoch)
end <- as.numeric(as.Date("2026-01-01") - epoch)
horizon <- 14
month_starts <- seq(as.Date("2025-01-01"), as.Date("2025-12-01"), by = "month")
dates <- sort(c(month_starts, month_starts + 14))
origins <- data.frame(origin = seq_along(dates), date = as.character(dates))
# The August 1 date was dropped retrospectively in the paper.
origins <- origins[origins$date != "2025-08-01", ]
graph <- ns$cran_graph_create(initial)
previous <- start
for (i in seq_len(nrow(origins))) {
  date <- origins$date[i]
  time <- as.numeric(as.Date(date) - epoch)
  replay <- records[times >= previous & times < time]
  if (length(replay)) ns$cran_graph_replay(graph, replay)
  state <- people_at(ns$cran_graph_snapshot(graph), time)
  schedule <- records[times >= time & times < time + horizon]
  save_replay(list(state = state, t = time, date = date, schedule = schedule),
              file.path(output, paste0("origin", i, ".rds")), compress = FALSE)
  previous <- time
}
write.csv(origins, file.path(output, "origins.csv"), row.names = FALSE)

major <- function(line) as.integer(sub("^.*@", "", line))
nodes <- initial$names
edges <- matrix(nodes[initial$edges + 1L], ncol = 2L)
lines <- list2env(split(nodes, family(nodes)), parent = emptyenv())
incoming <- list2env(split(edges[, 1L], edges[, 2L]), parent = emptyenv())
records_2025 <- records[times >= start & times < end]
cohorts <- migrations <- list()
for (i in seq_along(records_2025)) {
  record <- records_2025[[i]]
  candidates <- list()
  for (line in record$births) {
    name <- family(line)
    older <- lines[[name]]
    if (length(older) && major(line) > max(major(older))) candidates[[line]] <- older
    lines[[name]] <- c(older, line)
  }
  added <- record$add
  deleted <- record$delete
  for (j in seq_len(nrow(deleted))) {
    edge <- deleted[j, ]
    incoming[[edge[2L]]] <- setdiff(incoming[[edge[2L]]], edge[1L])
  }
  for (j in seq_len(nrow(added))) {
    edge <- added[j, ]
    incoming[[edge[2L]]] <- union(incoming[[edge[2L]]], edge[1L])
    old_targets <- deleted[deleted[, 1L] == edge[1L], 2L]
    if (any(family(old_targets) == family(edge[2L]) & major(old_targets) < major(edge[2L])))
      migrations[[length(migrations) + 1L]] <- data.frame(time = record$time, source = edge[1L],
        source_family = family(edge[1L]), target = edge[2L])
  }
  for (line in names(candidates)) {
    older <- candidates[[line]]
    consumers <- as.character(unlist(mget(older, envir = incoming, ifnotfound = list(character())),
                                    use.names = FALSE))
    exposed <- sort(setdiff(family(consumers), c(family(line), family(incoming[[line]]))))
    cohorts[[length(cohorts) + 1L]] <- list(target = line, origin = record$time, record = i,
                                           older = older, exposed = exposed)
  }
}
migrations <- do.call(rbind, migrations)
if (is.null(migrations))
  migrations <- data.frame(time = numeric(), source = character(), source_family = character(), target = character())
save_replay(cohorts, file.path(output, "cohorts.rds"))
write.csv(migrations, file.path(output, "observed_migrations.csv"), row.names = FALSE)

observed_migration <- function(cohort, horizon) {
  rows <- migrations[migrations$target == cohort$target & migrations$time > cohort$origin &
                      migrations$time < cohort$origin + horizon &
                      migrations$source_family %in% cohort$exposed, ]
  rows <- rows[order(rows$time), ]
  rows[!duplicated(rows$source_family), ]
}
audit <- lapply(cohorts, function(cohort) {
  available <- end - cohort$origin
  result <- data.frame(target = cohort$target, date = as.character(epoch + cohort$origin),
                       origin = cohort$origin, exposed = length(cohort$exposed), available = available)
  for (days in c(14, 30, 90))
    result[[paste0("migrated_", days)]] <- if (available >= days)
      nrow(observed_migration(cohort, days)) else NA_integer_
  result
})
audit <- do.call(rbind, audit)
audit <- audit[order(-audit$exposed, audit$origin, audit$target), ]
write.csv(audit, file.path(output, "cohort_audit.csv"), row.names = FALSE)

# Use the recorded CSV times for the cohort inputs, as in the archived replay.
migrations <- read.csv(file.path(output, "observed_migrations.csv"))
eligible <- Filter(function(cohort) length(cohort$exposed) && end - cohort$origin >= horizon, cohorts)
cohorts <- eligible[order(vapply(eligible, `[[`, 0., "origin"), vapply(eligible, `[[`, "", "target"))]
graph <- ns$cran_graph_create(initial)
previous <- 0L
summary <- vector("list", length(cohorts))
for (i in seq_along(cohorts)) {
  cohort <- cohorts[[i]]
  if (cohort$record > previous)
    ns$cran_graph_replay(graph, records_2025[seq.int(previous + 1L, cohort$record)])
  previous <- cohort$record
  cohort$state <- people_at(ns$cran_graph_snapshot(graph), cohort$origin, post_batch = TRUE)
  cohort$history_n <- findInterval(cohort$origin + 1e-8, times)
  stopifnot(abs(times[cohort$history_n] - cohort$origin) < 1e-8)
  migrations_i <- observed_migration(cohort, horizon)
  cohort$observed <- list(time = migrations_i$time - cohort$origin, family = migrations_i$source_family)
  save_replay(cohort, file.path(output, sprintf("cohort_%03d.rds", i)), compress = FALSE)
  summary[[i]] <- data.frame(id = i, target = cohort$target, date = as.character(epoch + cohort$origin),
                             origin = cohort$origin, exposed = length(cohort$exposed),
                             observed = nrow(migrations_i), history_n = cohort$history_n)
}
write.csv(do.call(rbind, summary), file.path(output, "cohorts.csv"), row.names = FALSE)
cat(sprintf("Prepared %d updates, %d network origins and %d post-release cohorts.\n",
            length(records), nrow(origins), length(cohorts)))
