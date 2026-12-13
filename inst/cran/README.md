# Which packages change their dependencies?

An edge from B@1 to A@1 means that major version 1 of B depends on
major version 1 of A. A single update can introduce several versions and
change several dependencies. The example below scores two updates. A
publishes A@2, then B switches from A@1 to A@2.

~~~r
library(hawkesNet)
t0 <- as.numeric(as.POSIXct("2025-01-01", tz = "UTC"))
births <- c("A@1" = t0 - 86400, "B@1" = t0 - 86400)
old <- rbind(c("B@1", "A@1"))
release <- list(time = t0 + 2, births = "A@2")
migration <- list(time = t0 + 602, delete = old, add = rbind(c("B@1", "A@2")))
observed <- list(release, migration)
data <- cran_update_data(births, old, observed)

loglik_cran_updates(data, by_event = TRUE)
sapply(c("CS-pair", "CS-1", "PA"), function(law) {
  loglik_cran_updates(data, cran_parameters(law))
})
~~~

The release column scores which versions participated. The edits column
scores what they did, given the releases. Their sum is the log probability
of the complete update given its time and the earlier graph.
A higher total means a higher probability for that update.

## Prepare your data

* Give each initial version a unique label such as B@1 and its first
  publication time in Unix seconds. Start with at least two versions.
  Supply each directed edge once in a two-column character matrix.
* Collapse publications within each fixed ten-minute UTC bin to net changes.
  Omit empty bins. Use the first qualifying publication second as the time.
  Put all births, additions and deletions in the same record. A new major
  is a new vertex. Old versions remain in the graph. For several births
  in one bin, the optional numeric vector named **published** gives their
  individual publication seconds in the same order.
* Include past updates before the estimation window to initialise the
  history. Include at least a week for the upstream activity count.
  The paper starts scoring in 2020, fits through 2023 and evaluates
  separately on 2024 and 2025.
* Optionally supply a personnel data frame. Each row replaces the package
  roster for that bin and subsequent bins. Use the same integer ID for
  a person across packages. A new major version inherits the package's
  last known roster until a replacement is recorded. Names and email
  addresses are unnecessary.
  Without rosters, all shared-person indicators are zero and the
  corresponding coefficients cannot be estimated.

~~~r
staff <- data.frame(
  bin = floor((t0 - 86400) / 600),
  package = c("A", "B"),
  people = I(list(c(1L, 2L), 2L))
)
with_staff <- cran_update_data(births, old, observed, people = staff)
loglik_cran_updates(with_staff, by_event = TRUE)
~~~

## What the model draws

1. Choose new packages, packages publishing another major and existing
   versions editing dependencies. A debut within the previous six bins
   raises the rate of new packages. The weights for existing packages
   depend on age, direct neighbours and recent activity upstream.
2. Include extra weight for adopting the current highest major of an
   upstream package during the 14 days after its release bin closes.
   Half goes to a switch by an existing version and half to a new major
   using that upstream version. The weight decays with elapsed time.
   If several proposals select one version, the first determines how it
   edits. The likelihood accounts for every compatible route.
3. Add all new versions. Draw dependency edits on this common graph, then
   apply them together. Existing versions must make at least one edit.
   A new version may have no dependencies.

All three laws share the same seven release and adoption coefficients.
They differ in the background dependency edits.

| Law | Parameters in total | How edits are chosen |
| --- | ---: | --- |
| CS-pair | 14 | Single edits and joint proposals for a migration |
| CS-1 | 16 | Single edits with shared personnel and a higher-major interaction |
| PA | 13 | Single edits with degree, age, copying and higher-major effects |

The seven common coefficients are b (birth log rate), ell_U (edit log rate),
kappa (recent debut), theta (neighbour counts), xi_P (shared personnel),
s (adoption scale) and h (half-life in days). CS-pair also uses xi_P for
paired edits. The remaining terms are beta (dependency list size), ell_E
(log deletion rate at one dependency and, for CS-pair, the migration
reference rate), psi (popularity), eta_A (target age), zeta (copying),
xi_A and xi_D (shared personnel), zeta_M (adding a higher major) and
xi_HM (its interaction with shared personnel), where applicable.

## Estimate and evaluate

The two-update example is for scoring. Estimation needs a history with
variation in release types, personnel overlap, migrations and adoption.
With a complete history called **data**, run the following.

~~~r
primary <- fit_cran_updates(data)
summary(primary)
cs <- fit_cran_updates(data, "CS-1", reference = primary)
pa <- fit_cran_updates(data, "PA", reference = primary)

models <- list("CS-pair" = primary, "CS-1" = cs, PA = pa)
sapply(models, function(fit) {
  c(year2024 = loglik_cran_updates(data, fit, "2024-01-01", "2025-01-01"),
    year2025 = loglik_cran_updates(data, fit, "2025-01-01", "2026-01-01"))
})
~~~

Dates are UTC. The end is exclusive. Earlier events provide history, so
pass the complete series to each call. The first stage estimates the
background release and edit coefficients by likelihood. With those fixed,
the second stage estimates s and h by the complete-update likelihood.
The standard errors use the inverse Hessian within each stage, conditional
on earlier estimates. Singular or boundary blocks return missing errors.

The supplied coefficients come from the 2020–2023 fits with each adopted
dependency identified by its target version. When analysing your own data,
pass the fitted object to both scoring and simulation functions.
The study's package histories and personnel records are external inputs.

## Forecast

The following example uses the two updates above. Supply the next
publication times to simulate the edits alone, or let the M1b clock
generate both times and edits.

~~~r
set.seed(19)
simulate_cran_updates(data, t0 + c(1202, 1802))

events <- data.frame(time = c(t0 + 2, t0 + 602), existing = c(0, 1),
                     new_package = c(0, 0), new_major = c(1, 0))
timing <- cran_timing_data(events)
future <- simulate_cran_joint(data, timing, t0 + 1200, t0 + 86400)
length(future)
~~~

To simulate several paths from the same date, supply one seed per path.
The package reconstructs the starting graph once and gives each path its
own copy. Each path gives the same draws as a separate call with that seed.

~~~r
paths <- simulate_cran_joint(data, timing, t0 + 1200, t0 + 86400,
                             seeds = 101:116)
lengths(paths)
~~~

For your own fit, supply both models in the same call, for example
`simulate_cran_joint(data, timing, origin, to, parameters = primary, clock = fitted_clock)`.

The clock uses the first publication second, closes the bin to further
starts and adds excitation when the bin ends. A timing record counts
participating versions of each type. For the full study history include
2019 to initialise the clock. Use `fit_cran_timing(timing)` to re-estimate
the publication profile and the eight clock parameters. Their standard
errors treat the fitted profile and calendar as fixed. For coefficients
reported on the log scale, the Wald test against zero corresponds to a
value of one on the original scale. Use `se = FALSE` to skip the Hessian.

The supplied calendar uses the study's 2019 daily and within-day
profiles, with publication breaks reconstructed through 2023. For
another period, supply an hourly calendar as described in
help(cran_timing_data). Joint forecasts use the ordinary-day background,
freeze rosters at the origin and update the graph after each simulated
event. The returned list can be appended to the observed history.
