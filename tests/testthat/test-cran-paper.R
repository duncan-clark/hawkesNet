t0 <- 1577836800
initial <- c("A@1" = t0-86400, "B@1" = t0-86400)
old <- rbind(c("B@1","A@1"))
major <- list(time = t0 + 2, births = "A@2")
move <- list(time = t0 + 600, delete = old, add = rbind(c("B@1","A@2")))
laws <- c("CS-pair", "PA", "CS-1")
score <- function(updates, p = cran_parameters(), people = NULL) {
  d <- cran_update_data(initial, old, updates, people)
  loglik_cran_updates(d, p, by_event = TRUE)
}

test_that("the only alternatives have the same seven source terms", {
  par <- lapply(laws, cran_parameters)
  expect_equal(lengths(par), c(14L,13L,16L))
  for (p in par) {
    expect_identical(p[1:7], par[[1]][1:7])
    x <- score(list(major,move), p)
    expect_equal(x$release, score(list(major,move))$release)
    expect_equal(x$total, x$release+x$edits)
    expect_true(all(x$total <= 0))
  }
  expect_error(cran_parameters("CS-pair-add"), "Choose")
  expect_error(loglik_cran_updates(cran_update_data(initial), par[[1]][-1]), "complete")
})

test_that("the release law conditions on a nonempty draw and counts debuts", {
  p <- cran_parameters()
  d <- list(time=t0, births=c("C@1","D@1"))
  next_debut <- list(time=t0+3600, births="E@1")
  q <- score(list(d, next_debut),p)
  n <- exp(p["b"] + p["kappa"] * c(0,1))
  total <- n + exp(p["b"]) + exp(p["ell_U"])
  expect_equal(q$release, stats::dpois(c(2,1), n, log=TRUE) + n-total-log(-expm1(-total)))
})

test_that("a migration can be proposed as a pair or as two singles", {
  p <- cran_parameters()
  p["s"] <- 0
  tau <- unname(exp(p["ell_E"]))
  # B has exactly one addition, one deletion, and one migration candidate.
  expected <- 1-exp(-tau)+exp(-tau)*(1-exp(-1))*(1-exp(-tau))
  expected <- expected / (1-exp(-1-2*tau))
  expect_equal(exp(score(list(major,move),p)$edits[2]), expected)
  extra <- list(time=t0+600, add=move$add)
  drop <- list(time=t0+600, delete=old)
  for (law in laws) {
    prob <- vapply(list(move,extra,drop),function(x)
      exp(score(list(major,x),cran_parameters(law))$edits[2]),0)
    expect_equal(sum(prob), 1)
  }
})

test_that("the adoption route uses the focal edge even after a row permutation", {
  # B@2 adds A@2 and A@1. Only A@2 is forced. The older edge is much
  # likelier because B@1 already uses A@1, which can be copied.
  p <- cran_parameters()
  p[c("s","theta","eta_A","beta")] <- c(.1,0,0,0)
  x <- list(time=t0+600, births="B@2", add=rbind(c("B@2","A@1"),c("B@2","A@2")))
  sizes <- c(old=2^(1+unname(p["psi"])) * exp(unname(p["zeta"])),focal=1,other=1)
  pr <- -expm1(-sizes/sum(sizes))
  f0 <- pr[1]*pr[2]*(1-pr[3])
  forced <- pr[1]*(1-pr[3])
  # The new-major rate compares the two packages using their ages.
  weight <- 1/(1+c(600,86400+600)/(365.25*86400))
  rho <- exp(p["b"])*weight[2]/sum(weight)
  r <- p["s"]/2
  expected <- unname((rho*f0 + r*forced)/(rho+r))
  expect_equal(exp(score(list(major,x),p)$edits[2]),expected)
  x$add <- x$add[2:1,]
  expect_equal(exp(score(list(major,x),p)$edits[2]),expected)
  expect_equal(exp(score(list(major,x),p)$edits[2]),
               exp(score(list(major,x),rev(p))$edits[2]))
})

test_that("opportunities expire at day 14 and never use future rosters", {
  p <- cran_parameters()
  zero <- p
  zero["s"] <- 0
  delayed <- move
  delayed$time <- delayed$time + 14*86400
  expect_equal(score(list(major,delayed),p), score(list(major,delayed),zero))
  delayed$time <- delayed$time - 600
  expect_false(isTRUE(all.equal(score(list(major,delayed),p), score(list(major,delayed),zero))))
  people <- data.frame(bin=(t0+1200)/600, package=c("A","B"),people=I(list(1L,1L)))
  expect_equal(score(list(major,move),p,people),score(list(major,move),p))
  people$bin <- people$bin-1
  expect_gt(score(list(major,move),p,people)$edits[2],score(list(major,move),p)$edits[2])
})

test_that("edits are checked on the common graph after births", {
  expect_error(score(list(move)), "Unknown version")
  expect_error(score(list(major,major)), "increasing")
  expect_error(score(list(list(time=t0,add=old))), "Invalid")
  expect_error(score(list(list(time=t0,delete=rbind(old,old)))), "duplicate")
  expect_error(score(list(list(time=t0,add=rbind(c("A@1","A@1"))))), "Invalid")
  expect_error(score(list(list(time=t0))), "Empty")
  expect_error(score(list(list(time=t0,births="B@1"))), "Reused")
  expect_error(score(list(list(time=t0,births=c("A@2","A@3")))), "Two new majors")
  expect_error(cran_update_data(initial, people = data.frame()), "roster")
  expect_error(fit_cran_updates(cran_update_data(initial,old,list(major)), "PA"),"reference")
})

test_that("a calendar window includes right censoring and closes the bin at the start", {
  events <- data.frame(time=t0+2,existing=0,new_package=0,new_major=1)
  d <- cran_timing_data(events,data.frame(time=t0,base=1,phase=1))
  clock <- list(parameters=c(log(10),0,0,log(.5),log(1/144),0,0,0),profile=rep(1,600))
  expected <- -2*10/86400 + log(-expm1(-10/86400))
  expect_equal(loglik_cran_timing(d,t0,t0+600,clock),expected)
  tail <- -10/144-.5*(1-exp(-1))
  expect_equal(loglik_cran_timing(d,t0+600,t0+1200,clock),tail)
  expect_equal(loglik_cran_timing(d,t0,t0+1200,clock),expected+tail)
  expect_error(loglik_cran_timing(d,t0,t0+1,clock),"boundary")
  expect_error(cran_timing_data(rbind(events,events)), "increasing")
})

test_that("scheduled and free-running draws replay, with no future records supplied", {
  data <- cran_update_data(initial,old,list(major,move))
  first <- cran_update_data(initial,old,list(major))
  for (p in lapply(laws,cran_parameters)) {
    times <- t0 + 600*(1:20)
    set.seed(22)
    path <- simulate_cran_updates(data,times,p)
    set.seed(22)
    expect_identical(path,simulate_cran_updates(first,times,p))
    d <- cran_update_data(initial,old,c(list(major),path))
    expect_true(is.finite(loglik_cran_updates(d,p)))
    expect_equal(loglik_cran_updates(d,p,from=t0+600),
                 sum(loglik_cran_updates(d,p,by_event=TRUE)$total[-1]))
  }
  clock <- cran_timing_data(data.frame(time=t0+2,existing=0,new_package=0,new_major=1))
  set.seed(53)
  path <- simulate_cran_joint(data,clock,t0+600,t0+86400)
  expect_true(length(path)>0)
  d <- cran_update_data(initial, old, c(list(major),path))
  expect_true(is.finite(loglik_cran_updates(d)))
  expect_true(all(d$times<t0+86400))
})

test_that("joint paths share the observed history and evolve independently", {
  people <- data.frame(bin = t0/600, package = c("A","B"),
                       people = I(list(1:2, 2:3)))
  data <- cran_update_data(initial,old,list(major,move),people)
  clock <- cran_timing_data(data.frame(time=t0+2,existing=0,new_package=0,new_major=1))
  paths <- function(seeds=NULL) simulate_cran_joint(data,clock,t0+600,t0+86400,p,seeds=seeds)
  for (p in lapply(laws,cran_parameters)) {
    seeds <- c(123,356,123)
    single <- lapply(seeds,function(s) {
      set.seed(s)
      paths()
    })
    expect_identical(paths(seeds),single)
    expect_identical(paths(seeds[1]),single[1])
    expect_identical(single[[1]],single[[3]])
  }
  for (x in list(numeric(),NA_real_,Inf,1.5,"bad",2^32,matrix(1))) {
    expect_error(paths(x),"integer seeds")
  }
})

test_that("two possible new majors can be paired with the same deletion", {
  births <- c(initial,"A@2"=t0-86400,"A@3"=t0-86400)
  q <- numeric(7)
  for (i in 1:7) {
    bits <- as.logical(intToBits(i)[1:3])
    u <- list(time=t0+2,add=cbind("B@1",c("A@2","A@3"))[bits[1:2],,drop=FALSE],
              delete=if (bits[3]) old)
    d <- cran_update_data(births,old,list(u))
    q[i] <- exp(loglik_cran_updates(d,by_event=TRUE)$edits)
  }
  expect_equal(sum(q),1)
  # Direct enumeration over independent singleton and pair proposals.
  tau <- unname(exp(cran_parameters()["ell_E"]))
  law <- poisson_proposals(list("a","b","d",c("a","d"),c("b","d")),
                           c(.5,.5,tau,tau/2,tau/2),nonempty=TRUE)
  expect_equal(q[7],exp(logprob_update(law,c("a","b","d"))))
})

test_that("training excludes the holdout and handles missing covariates explicitly", {
  d <- cran_update_data(initial,old,list(major,move))
  expect_error(fit_cran_updates(d),"personnel")
  later <- list(time=t0+1200,delete=old)
  x <- cran_update_data(initial,old,list(major,move,later))
  expect_equal(loglik_cran_updates(x,to=t0+1200), loglik_cran_updates(d))
  expect_error(loglik_cran_updates(x),"Invalid")
  expect_error(loglik_cran_updates(x,from=t0+1800),"No updates")
})

test_that("simulated migration frequency matches the exact event law", {
  # Two vertices, one exposed old edge, and a third vertex just released.
  d <- cran_update_data(initial, old, list(major))
  p <- cran_parameters()
  p["s"] <- .3
  expected <- exp(score(list(major,move),p)$total[2])
  set.seed(598)
  hits <- replicate(600L, {
    u <- simulate_cran_updates(d, t0+600, p)[[1]]
    !length(u$births) && identical(unname(u$add), unname(move$add)) &&
      identical(unname(u$delete), unname(old))
  })
  expect_lt(abs(mean(hits)-expected),5*sqrt(expected*(1-expected)/length(hits)))
})

test_that("a new major inherits its package roster until the next recorded change", {
  p <- cran_parameters()
  p["s"] <- 0
  rosters <- data.frame(bin=t0/600-1, package=c("A","B"), people=I(list(1L,1L)))
  shared <- score(list(major,move),p,rosters)
  explicit <- rbind(rosters, data.frame(bin=t0/600,package="A",people=I(list(1L))))
  expect_equal(shared, score(list(major,move),p,explicit))
  distinct <- rbind(rosters, data.frame(bin=t0/600+1,package="A",people=I(list(2L))))
  expect_gt(shared$edits[2],score(list(major,move),p,distinct)$edits[2])
})
