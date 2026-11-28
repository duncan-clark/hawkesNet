# Run the predeclared paper forecasts on their observed origin graphs.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 6:8) stop(
  "Usage: Rscript run.R CACHE REPLAY TIMING FITS OUTPUT network|major|migration|downstream [WORKERS] [MAX_ORIGINS]"
)
cache <- args[1L]
replay <- args[2L]
timing_directory <- args[3L]
fit_directory <- args[4L]
out <- args[5L]
mode <- match.arg(args[6L], c("network", "major", "migration", "downstream"))
workers <- if (length(args) >= 7L) as.integer(args[7L]) else 1L
max_origins <- if (length(args) == 8L) as.integer(args[8L]) else Inf
stopifnot(workers >= 1L, max_origins >= 1L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- dirname(normalizePath(script))
source(file.path(here, "engine.R"))
source(file.path(here, "summaries.R"))
engine <- paper_engine(here, file.path(out, "cpp"))
if (mode %in% c("major", "migration")) {
  matched <- paper_engine(here, file.path(out, "cpp"), scheduled = TRUE)
  rhem <- readRDS(file.path(fit_directory, "rhem_fit.rds"))$par
}

read_stage <- function(directory, name) readRDS(file.path(directory, paste0(name, ".rds")))
timing <- read_stage(timing_directory, "timing")
days <- read.csv(file.path(timing_directory, "daily_calendar.csv"))
clock <- read.csv(file.path(timing_directory, "clock.csv"))$multiplier
records <- read_stage(replay, "records")
history <- read_stage(replay, "history")
times <- vapply(records, `[[`, 0, "time")
stopifnot(identical(times, vapply(history, `[[`, 0, "time")))
hours <- as.integer(round(24 * times))
family <- function(line) sub("@[^@]+$", "", line)
editors <- lapply(records, function(x) unique(family(c(x$add[, 1L], x$delete[, 1L]))))
risk_families <- unlist(jsonlite::fromJSON(file.path(cache, "actor_selection/families.json")),
                        use.names = FALSE)

read_fit <- function(law, history = TRUE) {
  prefix <- if (history) "history_" else "updates_60_"
  result <- read_stage(fit_directory, paste0(prefix, law, "_train"))
  result$sampler <- hawkesNet:::.cran_sampler_law(result)
  result$eta <- if (history) unname(result$upstream_edit_history) else 0
  stopifnot(length(result$eta) == 1L, is.finite(result$eta))
  result
}
cspair <- read_fit("CS-pair")

ground <- function(model, ordinary = FALSE) {
  p <- timing[[model]]$train$parameters
  get <- function(key) if (key %in% names(p)) p[[key]] else 0
  values <- c(exp(p[["log_mu"]]), exp(p[["log_alpha_short"]]), 0, exp(p[["log_tau_short"]]),
              1, get("delta"), get("gamma_B"), get("gamma_Delta"))
  kind <- switch(model, one = "M0", M2_shared = "M2", "M1")
  if ("log_amp_new_package" %in% names(p))
    values <- c(values, get("log_amp_new_package"), get("log_amp_new_major"))
  daily <- days$profile
  if (!ordinary) {
    daily[days$phase == "break"] <- daily[days$phase == "break"] * exp(p["log_break"])
    daily[days$phase == "reopening"] <- exp(p["log_reopening"])
  }
  list(timing = values, calendar = rep(daily, each = 24L) * clock, model = kind)
}
recent <- function(origin_hour) {
  take <- which(hours >= origin_hour - 168L & hours < origin_hour)
  list(recent_hours = rep(hours[take], lengths(editors[take])),
       recent_families = as.character(unlist(editors[take], use.names = FALSE)))
}
fast_graph <- function(state) {
  state$fast_mark_sampling <- TRUE
  engine$cran_graph_create(state)
}
joint <- function(graph, past, origin, fit, clock, options, migration = NULL) {
  options$coefficients <- fit$eta
  engine$cran_joint_path(graph, past, origin, 14, fit$sampler, fit$parameters, fit$release_parameters,
                         clock$timing, clock$calendar, clock$model, migration_cohort = migration,
                         downstream = options)
}
fixed_schedule <- function(records, counts = TRUE) lapply(records, function(r) {
  if (counts) {
    edited <- match(c(r$add[, 1L], r$delete[, 1L]), r$sources)
    stopifnot(!anyNA(edited))
    r$sizes <- tabulate(edited, nbins = length(r$sources))
  }
  r$add <- r$delete <- matrix(character(), 0L, 2L)
  r
})
matched_parameters <- function(fit) {
  names <- c("log_m_add", "log_m_delete", "popularity_add", "copy", "migration",
    "popularity_delete", "age_decay_add", "age_decay_delete", "log_m_migration",
    "mean_add_new_package", "mean_add_new_major", "mean_add_log_outdegree", "mean_delete_log_outdegree",
    "pair_popularity_add", "pair_popularity_delete", "pair_age_decay_add", "addition_shared_people",
    "deletion_shared_people", "migration_shared_people", "mixture_add_shift", "mixture_delete_shift",
    "mixture_migration_shift")
  p <- fit$parameters[names]
  stopifnot(all(is.finite(p)), p[["migration"]] == 0)
  unname(p)
}
event_frame <- function(time, family) data.frame(hour = as.integer(round(time * 24)) + 1L, family)
matched_outcome <- function(x) list(upstream = event_frame(x$time, x$family),
   new_major = event_frame(x$new_major_time, x$new_major_family))
joint_outcome <- function(x, origin_hour) {
  convert <- function(z) data.frame(hour = z$hour - origin_hour + 1L, family = z$family)
  list(upstream = convert(x$downstream), new_major = convert(x$new_major))
}

if (mode %in% c("major", "migration")) {
  manifest <- read.csv(file.path(replay, "cohorts.csv"))
  ctrl <- ground("batch_shared", ordinary = mode == "major")
  mark <- matched_parameters(cspair)
  type_weights <- c(1, exp(ctrl$timing[9:10]))
  amplitude <- vapply(history, function(update) {
    type <- update$release_class + 1L
    length(type)^(ctrl$timing[6] - 1) * sum(type_weights[type])
  }, 0.)
  run_origin <- function(i) {
    o <- read_stage(replay, sprintf("cohort_%03d", i))
    hour <- as.integer(round(24 * o$origin)) + 1L
    origin <- hour / 24
    take <- which(hours >= hour & hours < hour + 336L)
    past <- seq_len(o$history_n)
    stopifnot(tail(hours[past], 1L) == hour - 1L)
    memory <- sum(amplitude[past] * exp(-(hour - 1L - hours[past]) / (24 * ctrl$timing[4])))
    past_edits <- recent(hour)
    study_graph <- fast_graph(o$state)
    scheduled_graph <- matched$cran_graph_create(o$state)
    target <- family(o$target)
    replay_path <- function(path, beta = numeric(), observed = FALSE, parameters = mark) {
      matched$scheduled_downstream_path(scheduled_graph, path, parameters, cspair$release_parameters,
        cspair$sampler, origin, target, o$exposed, observed, beta, o$target, cspair$eta, past_edits)
    }
    simulated <- function(r, endpoint, migration = NULL) {
      seed <- if (mode == "major") 28112900L else 21061122L
      set.seed(seed + 1000L * i + r)
      opts <- c(endpoint, list(m1_memory = memory), past_edits)
      joint(study_graph, list(), origin, cspair, ctrl, opts, migration)
    }
    actual <- replay_path(records[take], observed = TRUE)
    stopifnot(length(actual$qualifying_migrations) == length(o$observed$family))
    counted <- fixed_schedule(records[take])
    last <- function(paths, require_edit) {
      relevant <- vapply(paths, function(r) {
        eligible <- family(r$sources) %in% o$exposed
        if (require_edit) eligible <- eligible & r$sizes > 0L
        any(eligible)
      }, FALSE)
      paths[seq_len(max(c(0L, which(relevant))))]
    }
    counted <- last(counted, TRUE)
    conditional <- function(r, beta = numeric()) {
      set.seed(27112800L + 1000L * i + r)
      replay_path(counted, beta)
    }
    if (mode == "major") {
      endpoint <- list(target = o$target, families = o$exposed)
      paths <- lapply(seq_len(24L), function(r) joint_outcome(simulated(r, endpoint), hour))
      return(list(id = i, exposed = length(o$exposed), observed = matched_outcome(actual),
                  paths = list("CS-pair" = lapply(seq_len(24L), function(r) matched_outcome(conditional(r))),
                    RHEM = lapply(seq_len(24L), function(r) matched_outcome(conditional(r, rhem))),
                    "Simulated releases with upstream edit history" = paths)))
    }
    scheduled <- last(fixed_schedule(records[take], counts = FALSE), FALSE)
    counts <- function(r, label) {
      if (label == "Joint") {
        x <- simulated(r, list(families = character()), o[c("target", "exposed")])
        return(length(x$migration_cohort$time))
      }
      if (label == "Schedule only") {
        set.seed(21161110L + 1000L * i + r)
        return(length(replay_path(scheduled, parameters = unname(cspair$parameters))$qualifying_migrations))
      }
      beta <- if (label == "RHEM") rhem else numeric()
      length(conditional(r, beta)$qualifying_migrations)
    }
    reps <- c(Joint = 16L, "Schedule only" = 32L, "CS-pair matched" = 32L, RHEM = 24L)
    simulated_counts <- lapply(names(reps), function(label)
      data.frame(model = label, replicate = seq_len(reps[label]),
                 count = vapply(seq_len(reps[label]), counts, 0L, label = label)))
    list(observed = length(actual$qualifying_migrations), draws = do.call(rbind, simulated_counts))
  }
} else if (mode == "downstream") {
  manifest <- read.csv(file.path(replay, "downstream.csv"))
  ctrl <- ground("batch_shared")
  fits <- list("CS-pair" = read_fit("CS-pair", FALSE), "CS-pair + upstream edit history" = cspair)
  run_origin <- function(i) {
    o <- read_stage(replay, sprintf("downstream_%03d", i))
    g <- fast_graph(o$state)
    hour <- as.integer(round(24 * o$origin))
    stopifnot(hours[o$history_n] + 1L == hour)
    past <- history[seq_len(o$history_n)]
    options <- c(list(families = o$cohort), recent(hour))
    paths <- lapply(fits, function(fit) lapply(seq_len(24L), function(r) {
      set.seed(28300412L + 1000L * i + r)
      joint(g, past, o$origin, fit, ctrl, options)$downstream$hour - hour + 1L
    }))
    list(observed = o$observed$hour - hour + 1L, paths = paths)
  }
} else {
  manifest <- read.csv(file.path(replay, "origins.csv"))
  specs <- data.frame(law = c("PA", "CS-1", rep("CS-pair", 5L), "PA"),
                      model = c(rep("batch_shared", 3L), "one", "batch", "M1_shared", rep("M2_shared", 2L)),
                      reps = c(16L, 16L, 16L, 8L, 16L, 16L, 16L, 8L))
  fits <- setNames(lapply(unique(specs$law), read_fit), unique(specs$law))
  clocks <- setNames(lapply(unique(specs$model), ground), unique(specs$model))
  run_origin <- function(i) {
    o <- read_stage(replay, paste0("origin", i))
    g <- fast_graph(o$state)
    lookup <- match(risk_families, unique(family(o$state$names))) - 1L
    past <- lapply(history[times < o$t], function(x) {
      x$families <- lookup[x$families + 1L]
      stopifnot(!anyNA(x$families))
      x
    })
    options <- c(list(families = character()), recent(round(24 * o$t)))
    observed <- migration_times(o$schedule) - o$t
    migration <- list(origin = i, observed = observed)
    rows <- vector("list", nrow(specs))
    endpoints <- NULL
    for (j in seq_len(nrow(specs))) {
      law <- specs$law[j]
      model <- specs$model[j]
      endpoint <- law == "CS-pair" && model == "batch_shared"
      options$endpoint <- if (endpoint) TRUE else NULL
      paths <- lapply(seq_len(specs$reps[j]), function(r) {
        set.seed(20261122L + i * 10000L + match(law, c("CS-1", "CS-pair", "PA")) * 100L +
                   r + if (model == "batch_shared") 0L else 1000000L * j)
        joint(g, past, o$t, fits[[law]], clocks[[model]], options)
      })
      if (endpoint) endpoints <- do.call(rbind, lapply(paths, `[[`, "endpoint"))
      migrations <- lapply(paths, `[[`, "migration_updates")
      if (model == "batch_shared" && law != "PA") migration[[law]] <- migrations
      rows[[j]] <- data.frame(origin = i, date = o$date, model, law, rep = seq_along(paths),
                              observed = min(c(observed, 14)), wait = vapply(migrations, function(x)
                                min(c(x, 14)), 0.))
    }
    invisible(engine$cran_graph_replay(g, o$schedule))
    list(waits = do.call(rbind, rows), migration = migration,
         endpoint = rbind(engine$cran_history_endpoint(g), endpoints))
  }
}

ids <- seq_len(min(nrow(manifest), max_origins))
checkpoint <- file.path(out, paste0(mode, "-paths"))
dir.create(checkpoint, showWarnings = FALSE)
paths <- parallel::mclapply(ids, function(i) {
  file <- file.path(checkpoint, sprintf("%03d.rds", i))
  if (file.exists(file)) return(readRDS(file))
  result <- run_origin(i)
  temporary <- tempfile(tmpdir = checkpoint)
  saveRDS(result, temporary)
  if (!file.rename(temporary, file)) stop("Could not save ", file)
  message(mode, " origin ", i, " complete")
  result
}, mc.cores = workers, mc.preschedule = FALSE)
if (!all(vapply(paths, is.list, FALSE))) stop("Forecast failed. Inspect the first error above.")
write_forecasts(mode, paths, out)
