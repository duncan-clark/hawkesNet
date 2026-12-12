# Re-run the bundled versus edit-level experiment described in the supplement.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(1L, 2L))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
# R can encode spaces in the --file argument on Unix.
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
Rcpp::sourceCpp(file.path(dirname(script), "bundle_model.cpp"),
                cacheDir = Sys.getenv("HAWKES_SIM_COMPILE_CACHE", tempdir()))
smoke <- "--smoke" %in% args
horizon <- if (smoke) 50 else 3000
replicates <- if (smoke) 2L else 100L

mark_path <- function(path, width) {
  if (is.na(width)) {
    return(data.frame(time = path$time, degree = path$degree_before + path$size,
                      size = path$size, multiplicity = 1))
  }
  if (width == 0) {
    return(data.frame(time = path$time, degree = path$degree_before + path$size,
                      size = 1, multiplicity = path$size))
  }
  jitter <- unlist(lapply(path$size, function(n) sort(runif(n, 0, width))))
  time <- rep(path$time, path$size) + jitter
  degree <- rep(path$degree_before, path$size) + sequence(path$size)
  order <- order(time[time < horizon])
  data.frame(time = time[time < horizon][order], degree = degree[time < horizon][order],
             size = 1, multiplicity = 1)
}

fit_path <- function(path, width) {
  grouped <- is.na(width)
  kernels <- if (grouped || width == 0) 1L else 2L
  data <- mark_path(path, width)
  n <- sum(data$multiplicity)
  stopifnot(n > 0)
  log_degree <- log1p(data$degree)
  log_size <- log(data$size)
  last <- result <- NULL
  evaluate <- function(p) {
    if (!identical(last, p)) {
      result <<- bundle_likelihood(p, data$time, log_degree, log_size,
                                   data$multiplicity, horizon, kernels, grouped)
      last <<- p
    }
    result
  }
  degree_column <- 2L * kernels + 2L
  length_par <- degree_column + grouped
  lower <- c(log(.001), rep(log(1e-6), kernels), rep(log(.01), kernels),
             rep(-4, length_par - degree_column + 1L))
  upper <- c(log(100), rep(log(1e5), kernels), rep(log(1e5), kernels),
             rep(4, length_par - degree_column + 1L))
  mu <- max(.01, .6 * sum(data$multiplicity) / horizon)
  slow <- c(.8, 2, 4)
  starts <- lapply(slow, function(beta) {
    if (kernels == 1L)
      return(c(log(c(mu, .5, beta)), 0, if (grouped) 0))
    c(log(c(mu, .5, 1 / width, beta, beta / width)), 0)
  })
  likelihood <- function(p) -evaluate(p)$loglik / n
  gradient <- function(p) -evaluate(p)$gradient / n
  fits <- lapply(starts, function(start) {
    optim(start, likelihood, gradient, method = "L-BFGS-B", lower = lower, upper = upper,
          control = list(maxit = 600L, factr = 10000, pgtol = 1e-8))
  })
  fit <- fits[[which.min(vapply(fits, `[[`, 0., "value"))]]
  score <- gradient(fit$par)
  score[fit$par <= lower + 1e-7 & score > 0] <- 0
  score[fit$par >= upper - 1e-7 & score < 0] <- 0
  information <- n * optimHess(fit$par, likelihood, gradient)
  se <- tryCatch(sqrt(diag(chol2inv(chol(information))))[degree_column],
                 error = function(e) NA_real_)
  gamma <- fit$par[degree_column]
  data.frame(branching = evaluate(fit$par)$branching, gamma = gamma,
             delta = if (grouped) fit$par[length_par] else NA_real_, se = se,
             rejected = is.finite(se) && abs(gamma) > qnorm(.975) * se,
             max_projected_score = max(abs(score)), convergence = fit$convergence, events = n)
}

# Check the analytic score, including simultaneous edit contributions.
p <- c(log(c(1, .5, 2)), .08)
evaluate <- function(par) bundle_likelihood(par, c(.1, .1, .7), log(2:4),
                                            rep(0, 3), c(1, 2, 1), 1, 1L, FALSE)
steps <- diag(1e-5, length(p))
numerical <- apply(steps, 2, function(step) {
  (evaluate(p + step)$loglik - evaluate(p - step)$loglik) / 2e-5
})
stopifnot(max(abs(numerical - evaluate(p)$gradient)) < 1e-6)

scenarios <- data.frame(name = c("unmarked", "size_effect"), K = c(.5, .25), delta = c(0, .7))
conditions <- c(updates = NA_real_, tied_edits = 0, spread_0.01 = .01, spread_0.1 = .1)
fits <- vector("list", nrow(scenarios) * replicates * length(conditions))
index <- 0L
for (scenario in seq_len(nrow(scenarios))) {
  for (i in seq_len(replicates)) {
    set.seed(27112800L + 1000L * scenario + i)
    path <- simulate_bundles(horizon, scenarios$K[scenario], scenarios$delta[scenario])
    for (condition in names(conditions)) {
      index <- index + 1L
      fits[[index]] <- cbind(scenario = scenarios$name[scenario], replicate = i,
                             analysis = condition, fit_path(path, conditions[[condition]]))
    }
  }
}
results <- do.call(rbind, fits)
summary <- do.call(rbind, lapply(split(results, list(results$scenario, results$analysis)), function(x) {
  data.frame(scenario = x$scenario[1L], analysis = x$analysis[1L], replicates = nrow(x),
             branching_mean = mean(x$branching), branching_lower = quantile(x$branching, .025),
             branching_upper = quantile(x$branching, .975), gamma_mean = mean(x$gamma),
             delta_mean = if (all(is.na(x$delta))) NA_real_ else mean(x$delta),
             rejection_rate = mean(x$rejected), valid_wald = sum(is.finite(x$se)),
             converged = sum(x$convergence == 0),
             projected_score_passes = sum(x$max_projected_score < 1e-5))
}))
write.csv(results, file.path(args[1L], "bundle_fits.csv"), row.names = FALSE)
write.csv(summary, file.path(args[1L], "bundle_summary.csv"), row.names = FALSE)
