test_that("network summaries retain positive estimates and test signed coefficients", {
  model <- network_update_model(timing = "M1", threshold = 5)
  set.seed(12)
  path <- simulate_network_updates(model, horizon = 6)
  fixed <- setdiff(names(model$parameters), c("mu", "theta_A"))
  fit <- fit_network_updates(path, model, fixed = fixed)
  s <- summary(fit)
  tab <- coef(s)

  expect_equal(coef(fit), fit$parameters)
  expect_equal(tab[, "Estimate"], coef(fit))
  expect_equal(tab[, "Std. Error"], fit$standard_errors)
  expect_equal(diag(vcov(fit)), fit$standard_errors^2)
  expect_true(all(is.na(vcov(fit)[fixed, ])))
  expect_true(all(is.na(tab[fixed, -1])))
  expect_true(all(is.finite(tab["mu", 1:2])))
  expect_true(all(is.na(tab["mu", 3:4])))
  z <- tab["theta_A", 1] / tab["theta_A", 2]
  expect_true(is.finite(z))
  expect_equal(tab["theta_A", 3], z)
  expect_equal(tab["theta_A", 4], 2 * pnorm(-abs(z)))
  mu_line <- grep("^mu +", capture.output(print(s)), value = TRUE)
  expect_length(strsplit(trimws(mu_line), " +")[[1]], 3L)
  expect_equal(as.numeric(confint(fit, "mu")),
               tab["mu", 1] + qnorm(c(.025, .975)) * tab["mu", 2])
  expect_equal(nobs(fit), length(path$times))
  expect_equal(attr(logLik(fit), "df"), 2L)
  expect_equal(AIC(fit), 4 - 2 * fit$loglik)
  expect_output(print(fit), "static feedback")
  expect_output(print(s), "Fixed parameters")
  expect_output(print(s), "Optimisation converged")
})

test_that("summaries explain missing uncertainty and fixed parameters", {
  m <- network_update_model(timing = "M1", threshold = 10000)
  set.seed(82)
  path <- simulate_network_updates(m, horizon = 8)
  fixed <- names(m$parameters)
  all_fixed <- fit_network_updates(path, m, fixed = fixed)
  expect_equal(attr(logLik(all_fixed), "df"), 0L)
  expect_output(print(summary(all_fixed)), "All parameters held fixed")

  no_se <- fit_network_updates(path, m, fixed = setdiff(fixed, "mu"), hessian = FALSE)
  expect_true(all(is.na(coef(summary(no_se))[, -1])))
  expect_output(print(summary(no_se)), "Standard errors were not requested")
  expect_false(any(grepl("Wald tests", capture.output(print(summary(no_se))))))

  flat <- fit_network_updates(path, m, fixed = setdiff(fixed, "gamma_B"))
  expect_true(all(is.na(coef(summary(flat))["gamma_B", -1])))
  expect_output(print(summary(flat)), "observed information")

  # One event in 0.02 time units puts the unconstrained rate above the upper bound.
  short <- network_update_data(.01, list(list(births = 0, anchor = 1, add = integer(), delete = 2)),
                               matrix(c(0, 1, 1, 0), 2), .02)
  at_bound <- fit_network_updates(short, m, fixed = setdiff(fixed, "mu"))
  expect_true(is.na(coef(summary(at_bound))["mu", 2]))
  expect_output(print(summary(at_bound)), "At numerical bounds +mu")
})

test_that("saved CRAN update fits work without the new metadata", {
  p <- cran_parameters("PA")
  fit <- structure(list(parameters = p, standard_errors = p * 0 + .1, law = "PA",
                        window = c(0, 86400), loglik = -5, convergence = c(edits = 0L)),
                   class = "cran_fit")
  tab <- coef(summary(fit))
  expect_equal(tab[, 1], coef(fit))
  constrained <- c("s", "h", "eta_A")
  signed <- setdiff(names(p), constrained)
  expect_equal(tab[, 2], fit$standard_errors)
  expect_true(all(is.na(tab[constrained, 3:4])))
  expect_equal(tab[signed, 3], p[signed] / .1)
  expect_equal(tab[signed, 4], 2 * pnorm(-abs(p[signed] / .1)))
  expect_true(is.na(nobs(fit)))
  expect_output(print(summary(fit)), "come from CS-pair")

  fit$standard_errors[c("b", "ell_U", "kappa")] <- c(0, Inf, NA)
  tab <- coef(summary(fit))
  expect_true(all(is.na(tab[c("b", "ell_U", "kappa"), 3:4])))
  expect_true(is.finite(tab["theta", 3]))
})

test_that("clock summaries count in-window starts and withhold unreliable tests", {
  events <- data.frame(time = c(-598, 2, 1269, 5410, 86500), existing = 1,
                       new_package = 0, new_major = 0)
  calendar <- data.frame(time = (0:23) * 3600, base = 1, phase = 1)
  data <- cran_timing_data(events, calendar)
  fit <- fit_cran_timing(data, from = 0, to = 86400)
  expect_equal(nobs(fit), 3L)
  tab <- coef(summary(fit))
  expect_equal(tab[, 1], coef(fit))
  expect_true(all(is.na(tab[, -1])))
  expect_output(print(summary(fit)), "Standard errors are unavailable")
  no_se <- fit_cran_timing(data, from = 0, to = 86400, se = FALSE)
  expect_identical(coef(no_se), coef(fit))
  expect_output(print(summary(no_se)), "Standard errors were not requested")
})

test_that("clock summaries test all eight coefficients on the reported scale", {
  # Include short gaps, all three calendar phases and varying release types.
  set.seed(80)
  origins <- sample(0:3599, 280)
  bins <- sort(unique(c(origins, origins[1:110] + sample(1:4, 110, replace = TRUE))))
  n <- length(bins)
  events <- data.frame(time = bins * 600 + sample(0:30, n, replace = TRUE),
                       existing = 1, new_package = rbinom(n, 1, .3),
                       new_major = rbinom(n, 1, .4))
  calendar <- data.frame(time = (0:601) * 3600, base = 1, phase = rep(1:3, length.out = 602))
  data <- cran_timing_data(events, calendar)
  fit <- fit_cran_timing(data, from = 0, to = 602 * 3600)
  tab <- coef(summary(fit))
  expect_equal(dim(tab), c(8L, 4L))
  expect_true(all(is.finite(tab)))
  expect_equal(tab[, 3], coef(fit) / fit$standard_errors)
  expect_equal(tab[, 4], 2 * pnorm(-abs(tab[, 3])))
  expect_output(print(summary(fit)), "publication profile and calendar")
})
