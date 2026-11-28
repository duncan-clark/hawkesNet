# Score hourly occupancy, randomized wait calibration and local information.
width <- if (mode == "hourly") 1 / 24 else min(diff(times))
grid <- window_data(cut_days[3], cut_days[4] + width + 1e-8, shift = width)
take <- which(grid$x$times > cut_days[3] + 1e-8 &
              grid$x$times <= cut_days[4] + 1e-8)[-1L]
lull <- as.numeric(as.Date(c("2025-08-01", "2025-08-18")) - calendar_origin)
keep <- grid$x$times[take] <= lull[1] + 1e-8 |
        grid$x$times[take - 1L] >= lull[2] - 1e-8
adjacent <- which(head(keep, -1L) & tail(keep, -1L))
set.seed(20261105)
draw <- runif(length(take))

bin_hazard <- function(p, window, model, indices) {
  spec <- layout(model, kernels)
  multiplier <- c(1, exp(p[spec$phase]))
  time <- window$x$times[indices]
  hazard <- exp(p[1]) * Reduce(`+`, lapply(1:3, function(k) {
    integral <- window$cum[[k]]
    multiplier[k] * (integral(time) - integral(time - width))
  }))
  excitation <- p
  excitation[1] <- -500
  for (k in seq_len(spec$k)) {
    tau <- exp(p[spec$tau[k]])
    intensity <- fit_eval(excitation, window, model, only = k)$intensity[indices]
    hazard <- hazard + intensity * tau * expm1(width / tau)
  }
  hazard
}

pit <- occupancy <- estimates <- uncertainty <- feedback <- list()
for (model in models) {
  p <- jobs[[model]]$train$parameters
  hazard <- bin_hazard(p, grid, model, take)
  total <- fit_eval(p, grid, model)$interval_compensator[take]
  stopifnot(all(total + 1e-7 >= hazard), all(hazard > 0))
  before <- pmax(0, total - hazard)
  transforms <- -expm1(-before) + draw * exp(-before) * (-expm1(-hazard))
  pit[[model]] <- transforms[keep]
  f <- sort(pit[[model]])
  j <- seq_along(f) / length(f)
  rows[[model]]$KS <- max(j - f, f - j + 1 / length(f))
  rows[[model]]$lag <- cor(transforms[adjacent], transforms[adjacent + 1L])

  for (i in 2:3) {
    start <- cut_days[i]
    end <- cut_days[i + 1L]
    window <- window_data(start, end + 1e-8, shift = width)
    events <- which(window$x$times > start + 1e-9 & window$x$times <= end + 1e-9)
    hazard <- bin_hazard(p, window, model, events)
    # Replace the all-bin survival costs with occupancy costs on occupied bins.
    total <- fit_eval(p, window, model)$compensator
    occupancy[[length(occupancy) + 1L]] <- data.frame(year = 2022L + i, model = model,
      n = length(events), score = sum(log(-expm1(-hazard)) + hazard) - total)
  }
  for (window in c("train", "full")) {
    info <- if (window == "train") train else full
    result <- jobs[[model]][[window]]
    p <- result$parameters
    free <- pmin(p - result$lower, result$upper - p) > 1e-5
    se <- rep(NA_real_, length(p))
    hessian <- sapply(which(free), function(j) {
      step <- p * 0
      step[j] <- 1e-4
      -(score(p + step, info, model)$gradient[free] -
        score(p - step, info, model)$gradient[free]) / (2 * step[j])
    })
    hessian <- (hessian + t(hessian)) / 2
    if (nrow(hessian) && min(eigen(hessian, symmetric = TRUE, only.values = TRUE)$values) > 1e-7)
      se[free] <- sqrt(diag(solve(hessian)))
    key <- paste(model, window)
    estimates[[key]] <- data.frame(model = model, window = window, term = names(p),
                                   estimate = unname(p), bound = !free)
    uncertainty[[key]] <- data.frame(estimates[[key]][1:4], se = se)
    if (model == "M1_shared") {
      extended <- c(p, gamma_Delta = 0)[layout("M2_shared", kernels)$names]
      log_rate <- function(p) log(fit_eval(p, info, "M2_shared")$intensity[info$take])
      derivatives <- sapply(c(names(p)[free], "gamma_Delta"), function(term) {
        step <- extended * 0
        step[term] <- 1e-5
        (log_rate(extended + step) - log_rate(extended - step)) / 2e-5
      })
      projected <- qr.resid(qr(derivatives[, names(p)[free], drop = FALSE]),
                            derivatives[, "gamma_Delta"])
      feedback[[window]] <- data.frame(window = window, standard_error = 1 / sqrt(sum(projected^2)))
    }
  }
}
write_result <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
write_result(do.call(rbind, rows), "timing")
write_result(do.call(rbind, occupancy), "grid_scores")
write_result(as.data.frame(pit), "pit")
write_result(do.call(rbind, estimates), "timing_parameters")
write_result(do.call(rbind, uncertainty), "timing_se")
if (length(feedback)) write_result(do.call(rbind, feedback), "feedback_check")
