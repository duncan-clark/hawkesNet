migration_times <- function(schedule) {
  migrated <- vapply(schedule, function(x) {
    expands <- function(edges) data.frame(source = edges[, 1L], target = family(edges[, 2L]),
                                           major = as.integer(sub("^.*@", "", edges[, 2L])))
    if (!nrow(x$add) || !nrow(x$delete)) return(FALSE)
    z <- merge(expands(x$add), expands(x$delete), by = c("source", "target"))
    any(z$major.x > z$major.y, na.rm = TRUE)
  }, FALSE)
  vapply(schedule[migrated], `[[`, 0., "time")
}

write_forecasts <- function(mode, paths, out) {
  write_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
  if (mode == "major") {
    saveRDS(paths, file.path(out, "major_release_gof_paths.rds"))
  } else if (mode == "migration") {
    observed <- sum(vapply(paths, `[[`, 0L, "observed"))
    rows <- do.call(rbind, lapply(paths, `[[`, "draws"))
    totals <- aggregate(count ~ model + replicate, rows, sum)
    summary <- lapply(split(totals, totals$model), function(x) {
      data.frame(model = x$model[1L], mean = mean(x$count), mcse = sd(x$count) / sqrt(nrow(x)))
    })
    write_table(rbind(data.frame(model = "Observed", mean = observed, mcse = NA),
                      do.call(rbind, summary)), "major_release_migration_counts")
  } else if (mode == "downstream") {
    models <- names(paths[[1L]]$paths)
    observed <- lapply(paths, `[[`, "observed")
    scores <- function(x) c(first_wait = min(c(x, 336L)) / 24, count = length(x))
    average <- function(x) rowMeans(vapply(x, scores, numeric(2)))
    rows <- rbind(Observed = average(observed), t(vapply(models, function(model)
      average(unlist(lapply(paths, function(x) x$paths[[model]]), recursive = FALSE)), numeric(2))))
    write_table(data.frame(model = rownames(rows), rows, row.names = NULL), "downstream_wait_summary")

    cumulative <- function(x) c(0, cumsum(tabulate(x, nbins = 336L)))
    metrics <- list(Survival = function(x) rowMeans(x == 0), Count = rowMeans)
    curves <- lapply(names(metrics), function(metric) {
      estimate <- metrics[[metric]]
      fitted <- lapply(models, function(model) {
        reps <- seq_along(paths[[1L]]$paths[[model]])
        trajectories <- vapply(reps, function(r) estimate(vapply(paths, function(x)
          cumulative(x$paths[[model]][[r]]), numeric(337))), numeric(337))
        bands <- t(apply(trajectories, 1L, quantile, c(.05, .95)))
        data.frame(model, metric, day = (0:336) / 24, mean = rowMeans(trajectories),
                   low = bands[, 1L], high = bands[, 2L])
      })
      observed_curve <- data.frame(model = "Observed", metric, day = (0:336) / 24,
        mean = estimate(vapply(observed, cumulative, numeric(337))), low = NA, high = NA)
      do.call(rbind, c(list(observed_curve), fitted))
    })
    write_table(do.call(rbind, curves), "joint_plot_curves")
  } else {
    waits <- do.call(rbind, lapply(paths, `[[`, "waits"))
    write_table(waits, "network_waits")
    summary <- lapply(split(waits, list(waits$model, waits$law), drop = TRUE), function(x) {
      origins <- split(x, x$origin)
      brier <- vapply(origins, function(s) (mean(s$wait <= 1) - (s$observed[1L] <= 1))^2, 0.)
      covered <- vapply(origins, function(s) {
        interval <- quantile(s$wait, c(.05, .95))
        interval[1L] <= s$observed[1L] && s$observed[1L] <= interval[2L]
      }, FALSE)
      means <- tapply(x$wait, x$rep, mean)
      data.frame(model = x$model[1L], law = x$law[1L], origins = length(origins),
        paths = length(means), observed = mean(x$observed), predicted = mean(x$wait),
        mcse = sd(means) / sqrt(length(means)), brier = mean(brier), coverage = sum(covered))
    })
    write_table(do.call(rbind, summary), "migration_wait_summary")
    migration <- lapply(paths, `[[`, "migration")
    saveRDS(migration, file.path(out, "cumulative_paths.rds"))
    labels <- c("observed", "CS-1", "CS-pair")
    counts <- vapply(labels, function(label) mean(vapply(migration, function(x) {
      if (label == "observed") length(x[[label]]) else mean(lengths(x[[label]]))
    }, 0.)), 0.)
    write_table(data.frame(law = labels, mean = counts), "joint_migration_counts")

    endpoint <- Reduce(`+`, lapply(paths, `[[`, "endpoint")) / length(paths)
    bins <- function(n) c(as.character(seq_len(n) - 1L), paste0(n, "+"))
    values <- lapply(seq_len(nrow(endpoint)), function(i) data.frame(replicate = i - 1L,
      bin = c(bins(16), bins(16), bins(10)), proportion = endpoint[i, ],
      statistic = rep(c("In-degree (dependents)", "Out-degree (dependencies)", "Shared partners"), c(17, 17, 11))))
    write_table(do.call(rbind, values), "endpoint_proportions")
  }
}
