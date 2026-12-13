# hawkesNet

`hawkesNet` is an R package for modelling **when a network changes** and
**which changes occur together**. For example, an actor might form a tie
to a newcomer and drop an existing tie in the same decision. The model
assigns one time and one probability to the whole update.

Start with the [small-network example](#simulate-and-fit-a-network), or
[enter your own updates](#use-your-own-updates). Both run without downloaded
data. The [CRAN dependency analysis](#cran-package-dependencies) includes a
small example you can run directly.

## Install

Use R 3.5 or later on macOS or Linux with a C++17 compiler. On macOS,
install the Xcode Command Line Tools if you do not already have them.
Run the following in R.

```r
install.packages("remotes")
remotes::install_github("duncan-clark/hawkesNet", upgrade = "never")
```

To install a local checkout instead, run `remotes::install_local(".", upgrade = "never")`
from the directory containing `DESCRIPTION`. Restart R if you already had
`hawkesNet` loaded.

## Simulate and fit a network

Start with two vertices joined by an edge. At each event the model adds any
new vertices, chooses one vertex (the **anchor**) and changes some of its
ties. A Hawkes process lets one update temporarily increase the rate of
further updates. Here we use preferential attachment (`PA`) for the edits
and let only past event times affect the update rate (`M0`).

```r
library(hawkesNet)

model <- network_update_model(mark = "PA", timing = "M0")
set.seed(12)
path <- simulate_network_updates(model, horizon = 50)

length(path$times)
path$updates[[1]]

fit <- fit_network_updates(path, model)
summary(fit)
```

With R 4.5 and this seed, there are 134 updates in 50 time units. The first
adds vertices 3, 4 and 5. Vertex 3 is the anchor and forms ties to 1, 2 and
5. All three ties have the same event time.

The summary shows the eight estimates, their standard errors, the log
likelihood and whether the optimiser converged. Here it converged with
no estimates at a bound. A short path can still give imprecise estimates.
The last two columns give approximate two-sided Wald tests against zero
for coefficients that can take either sign. Here that means `theta_A`
and `theta_D`. The other six parameters must be positive, so their test
columns are blank.

Use `coef(fit)` for the estimates, `coef(summary(fit))` for the table and
`confint(fit, "theta_A")` for an approximate 95% confidence interval.

| Estimate | Interpretation |
| --- | --- |
| `mu` | Background update rate. The example estimates about 1.69 updates per time unit before excitation. |
| `K`, `beta` | Under M0 each event raises the rate by `K`. That increase halves after `log(2) / beta` time units. |
| `omega_B` | Mean number of new vertices per update. |
| `omega_A`, `omega_D` | Mean numbers of addition and deletion proposals when eligible, before conditioning on an edit. Repeated proposals of the same edit count once. |
| `theta_A`, `theta_D` | Positive values favour higher-degree targets for additions and deletions, respectively. |

### Does the network affect when the next update occurs?

In this [worked example](inst/examples/fit_simulated_network.R), an update
contributes twice as much excitation when its anchor has at least five
ties just after the update. The script simulates 100 time units under
M1, fits all nine parameters starting with zero degree feedback, and
compares the estimates with the values used to simulate the network.
Run it in R to see how the numbers of vertices and edges change over time.
The `gamma_B` row of `summary(fit)` gives the estimated log multiplier.
Use `exp(coef(fit)["gamma_B"])` to compare the fitted multiplier with two.

## Use your own updates

The small-network model takes an **undirected** graph with at least two
vertices. Each event must have one known anchor. All edge edits in that
event must involve the anchor, and there must be at least one. Vertices
can join and stay in the network. Edges can be added or deleted.

Suppose we observe vertices 1 and 2 joined at time zero. At time 0.5 vertex
3 arrives and vertex 1 replaces its tie to 2 with a tie to 3. At time 1.3
vertex 3 also connects to 2. We continue observing until time 2.

```r
library(hawkesNet)

initial <- matrix(c(0, 1,
                    1, 0), nrow = 2)

observed <- network_update_data(
  initial = initial,
  times = c(0.5, 1.3),
  updates = list(
    list(births = 1, anchor = 1, add = 3, delete = 2),
    list(births = 0, anchor = 3, add = 2, delete = integer())
  ),
  horizon = 2
)

model <- network_update_model(mark = "PA", timing = "M0")
score <- loglik_network_updates(observed, model)
unlist(score[c("loglik", "timing", "marks")])
```

The total log likelihood (about −11.78) is the sum of the contributions
from event times and complete updates. Evaluating it also checks each edit
against the graph at that point. Two updates suffice to check the data
format. With a longer record, use `fit_network_updates(observed, model)`
and inspect the fit as above.

- Number the initial vertices by row of the adjacency matrix. Give new
  vertices the next available integers, in order.
- Use a single list entry for all edits at one event. `add` and `delete`
  contain the other ends of the ties, such as `c(2, 4)`. Use `integer()`
  when there are none.
- Supply strictly increasing event times between zero and `horizon`, in
  the same units. Include the final period without an update in `horizon`.

Check the anchor assumption before fitting your data. After the first
event, the model reuses the previous anchor with probability 0.9 and
otherwise draws uniformly from all vertices. This is a fixed choice.
Use `network_update_model(repeat_probability = 0)` for a uniform draw
at every event.

## Choose what the network affects

Keep the same data and change the arguments to `network_update_model()`.

| Question | Setting |
| --- | --- |
| Do updates favour targets with more ties? | `mark = "PA"` |
| Do edits favour particular patterns of ties, such as triangles? | `mark = "CS-1"` |
| Does excitation depend only on earlier event times? | `timing = "M0"` |
| Does the anchor's degree just after an update affect how much activity follows? | `timing = "M1"` |
| Can later changes to that anchor's degree alter the remaining excitation? | `timing = "M2"` |

By default M1 and M2 use whether the anchor has at least three ties.
The [model guide](inst/examples/NETWORK_UPDATES.md) explains other degree
summaries, fixing parameters and checking whether the data can distinguish
M2 from M1. The implementation stores an adjacency matrix and a timing
history that grows quadratically with the number of updates. Use it for
small networks and short records.

## Score a group of edits

For a single update, you can specify which edits may be proposed together.
Suppose a tie can be dropped and another added. Each can be proposed alone
or both can be proposed as a pair.

```r
library(hawkesNet)

law <- poisson_proposals(
  groups = list("drop", "add", c("drop", "add")),
  rates = c(0.20, 0.05, 0.15)
)
exp(logprob_update(law, c("drop", "add")))
set.seed(12)
sample_update(law)
```

The probability of observing both edits is about 0.147. This includes
cases where the pair was proposed and cases where both edits were proposed
separately. The rates are Poisson means. The default allows an empty draw.
Use `nonempty = TRUE` to condition on at least one edit.

This is a standalone tool for sampling and scoring sets of edits. You
choose the edit labels and check which edits are allowed. The network
fitter accepts `"PA"` and `"CS-1"` as its `mark` choices.

## CRAN package dependencies

Suppose B depends on the first major version of A. A releases a new
major, then B switches to it in the next ten-minute bin. These two
updates are enough to try the fitted CS-pair model.

```r
library(hawkesNet)

t0 <- as.numeric(as.POSIXct("2025-01-01", tz = "UTC"))
births <- c("A@1" = t0 - 86400, "B@1" = t0 - 86400)
old <- rbind(c("B@1", "A@1"))
release <- list(time = t0 + 2, births = "A@2")
switch_version <- list(time = t0 + 602, delete = old,
                       add = rbind(c("B@1", "A@2")))

history <- cran_update_data(births, old, list(release, switch_version))
scores <- loglik_cran_updates(history, by_event = TRUE)
scores
```

The first row scores the release of A@2. The second scores B's migration.
Each total adds the log probability of the chosen versions to the log
probability of their edits. The model allows the deletion and addition
to occur together in a single proposal.

Use `cran_parameters()` to inspect the 14 study estimates. The
[CRAN guide](inst/cran/README.md) shows how to supply your own history,
fit CS-pair, compare PA and CS-1 on the same release choices, and
simulate future times and edits. For several paths from one date, pass
one seed per path to the joint simulator. Full estimation requires the observed
history and dated personnel rosters.

The [simulation scripts](reproduction/simulation/README.md) reproduce the theory
figures and simulation studies from a Git checkout.

For the installed help, run `help(package = "hawkesNet")`. The
[archive guide](archive/README.md) identifies the versions used by older
growth, relational event and dyadic studies.
