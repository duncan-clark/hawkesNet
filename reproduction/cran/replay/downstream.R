# Reproduce the selection and observed follow-up of the 48 downstream origins.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || identical(args, "--help")) {
  cat("Usage: Rscript downstream.R HOURLY_CACHE PERSONNEL_RDS REPLAY [SNAPSHOT_DIR]\n")
  quit(status = if (length(args)) 0L else 2L)
}
if (!length(args) %in% 3:4) stop("Supply the hourly cache, personnel RDS and prepared replay directory")
cache <- normalizePath(args[1L], mustWork = TRUE)
output <- normalizePath(args[3L], mustWork = TRUE)
snapshots <- if (length(args) == 4L) args[4L] else file.path(cache, "summaries")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(script), "common.R"))

records <- readRDS(file.path(output, "records.rds"))
times <- vapply(records, `[[`, 0., "time")
hours <- as.integer(round(24 * times))
lookup <- which(times >= 90)
people <- hourly_people(args[2L])
seed <- graph_snapshot(snapshots, "2019-03-31", ns$.cran_publications(cache))
eval_start <- as.integer(as.Date("2025-01-01") - epoch) * 24L
eval_end <- as.integer(as.Date("2026-01-01") - epoch) * 24L
horizon <- 14L * 24L

# Family-level arcs can have several major-line edges. Maintain the number
# of edges per arc so deleting one line need not remove the family relation.
initial_families <- unique(family(seed$names))
births <- lapply(records[lookup], function(record) family(record$births))
born <- unlist(births, use.names = FALSE)
families <- unique(c(initial_families, born))
first <- c(rep(-Inf, length(initial_families)),
           rep(times[lookup], lengths(births))[match(setdiff(families, initial_families), born)])
families_by_name <- list2env(as.list(setNames(seq_along(families), families)), parent = emptyenv())
family_id <- function(line) as.integer(unlist(mget(family(line), families_by_name), use.names = FALSE))

initial_edges <- matrix(family_id(seed$names[seed$edges + 1L]), ncol = 2L)
initial_edges <- initial_edges[initial_edges[, 1L] != initial_edges[, 2L], , drop = FALSE]
counts <- lapply(split(initial_edges[, 1L], initial_edges[, 2L]), table)
incoming <- list2env(counts, parent = emptyenv())
change_arcs <- function(edges, delta) {
  if (!nrow(edges)) return(invisible(NULL))
  arcs <- matrix(family_id(as.character(edges)), ncol = 2L)
  arcs <- arcs[arcs[, 1L] != arcs[, 2L], , drop = FALSE]
  for (j in seq_len(nrow(arcs))) {
    from <- as.character(arcs[j, 1L])
    to <- as.character(arcs[j, 2L])
    tally <- incoming[[to]]
    count <- tally[from]
    if (!length(count) || is.na(count)) count <- 0L
    if (count + delta < 0L) stop("Observed replay has a negative family-edge count")
    tally[from] <- count + delta
    incoming[[to]] <- tally
  }
}

editors <- lapply(records, function(record) unique(family(c(record$add[, 1L], record$delete[, 1L]))))
cohorts <- vector("list", length(records))
for (i in lookup[hours[lookup] < eval_end - horizon]) {
  record <- records[[i]]
  change_arcs(record$delete, -1L)
  change_arcs(record$add, 1L)
  if (hours[i] < eval_start || !length(editors[[i]])) next
  editing <- unlist(mget(editors[[i]], families_by_name), use.names = FALSE)
  dependent <- lapply(mget(as.character(editing), incoming, ifnotfound = list(integer())),
                      function(tally) as.integer(names(tally)[tally > 0]))
  dependent <- sort(setdiff(unlist(dependent, use.names = FALSE), editing))
  cohorts[[i]] <- families[dependent[first[dependent] <= times[i] - 30]]
}
eligible <- which(lengths(cohorts) > 0L)
months <- format(epoch + hours[eligible] %/% 24L, "%Y-%m")
set.seed(20261128L)
selected <- sort(unlist(lapply(split(eligible, months), function(index) sample(index, min(4L, length(index))))))
origins <- hours[selected] + 1L

observed <- lapply(seq_along(selected), function(i) {
  followup <- which(hours >= origins[i] & hours < origins[i] + horizon)
  members <- lapply(editors[followup], intersect, y = cohorts[[selected[i]]])
  list(hour = rep(hours[followup], lengths(members)), family = unlist(members, use.names = FALSE))
})
score <- function(i) {
  members <- cohorts[[selected[i]]]
  visits <- observed[[i]]
  elapsed <- (visits$hour + 1L - origins[i]) / 24L
  first_edit <- tapply(elapsed, visits$family, min)
  waits <- rep(horizon / 24L, length(members))
  waits[match(names(first_edit), members)] <- first_edit
  c(first_wait = min(waits), family_wait = mean(waits), count = length(elapsed),
    count_per_100 = 100 * length(elapsed) / length(members), distinct = length(first_edit),
    edited_fraction = length(first_edit) / length(members))
}
observed_table <- data.frame(origin = seq_along(origins), anchor_hour = hours[selected],
  anchor = format(as.POSIXct(epoch, tz = "UTC") + 3600 * hours[selected], tz = "UTC", usetz = TRUE),
  eligible_in_month = unname(table(months)[format(epoch + hours[selected] %/% 24L, "%Y-%m")]),
  cohort_size = lengths(cohorts[selected]), do.call(rbind, lapply(seq_along(selected), score)))
write.csv(observed_table, file.path(output, "downstream.csv"), row.names = FALSE)
edit_hours <- lapply(seq_along(observed), function(i) observed[[i]]$hour - origins[i] + 1L)
save_replay(edit_hours, file.path(output, "observed_edit_hours.rds"))

graph <- ns$cran_graph_create(seed)
previous <- lookup[1L] - 1L
for (i in seq_along(selected)) {
  last <- selected[i]
  ns$cran_graph_replay(graph, records[seq.int(previous + 1L, last)])
  previous <- last
  state <- ns$cran_graph_snapshot(graph)
  state$fast_mark_sampling <- TRUE
  known <- which(people$bin < as.integer(epoch_seconds / 600) + 6L * origins[i])
  known <- known[!duplicated(people$package[known], fromLast = TRUE)]
  known <- known[people$package[known] %in% family(state$names)]
  state$people <- setNames(people$people[known], people$package[known])
  recent <- which(hours >= origins[i] - 168L & hours < origins[i])
  observation <- list(state = state, cohort = cohorts[[last]], origin = origins[i] / 24L,
    anchor_hour = hours[last], history_n = last, observed = observed[[i]],
    recent_families = unlist(editors[recent], use.names = FALSE),
    recent_hours = rep(hours[recent], lengths(editors[recent])))
  save_replay(observation, file.path(output, sprintf("downstream_%03d.rds", i)), compress = FALSE)
}
cat(sprintf("Prepared %d downstream origins from %d eligible anchor hours.\n", length(selected), length(eligible)))
