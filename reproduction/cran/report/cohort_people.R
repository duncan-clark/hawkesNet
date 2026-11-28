# Personnel overlap and migration within upstream-release strata.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Usage: Rscript cohort_people.R WAREHOUSE PERSONNEL_RDS REPLAY OUTPUT")
db <- normalizePath(args[1L], mustWork = TRUE)
cohort_dir <- args[3L]
out <- args[4L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script)), "../replay/common.R"))
personnel <- hourly_people(args[2L])
package_rows <- split(seq_along(personnel$bin),personnel$package)
people_at <- function(package,bin) {
  rows <- package_rows[[package]]
  i <- findInterval(bin,personnel$bin[rows])
  if(i>0) personnel$people[[rows[i]]] else integer()
}
sql <- paste("SELECT package,(CAST(epoch/3600 AS INTEGER)*6) AS bin FROM releases",
             "WHERE date_source='Date/Publication' AND epoch < 1767225600 ORDER BY epoch")
pub <- read.csv(pipe(paste('sqlite3 -readonly -header -csv',shQuote(db),shQuote(sql))))
releases <- split(pub$bin,pub$package)
cohorts <- readRDS(file.path(cohort_dir,'cohorts.rds'))
observed <- read.csv(file.path(cohort_dir,'observed_migrations.csv'))
end <- as.numeric(as.Date('2026-01-01')-as.Date('2019-01-01'))
sample <- do.call(rbind,lapply(cohorts,function(o){
  if(!length(o$exposed) || end-o$origin<14) return(NULL)
  bin <- 2577168L+round(o$origin*144)
  upstream <- people_at(sub('@[^@]+$','',o$target),bin)
  downstream <- lapply(o$exposed,people_at,bin=bin)
  shared <- vapply(downstream,function(p)length(intersect(p,upstream))>0,FALSE)
  shared[lengths(downstream)==0 | length(upstream)==0] <- NA
  changed <- observed$source_family[observed$target==o$target & observed$time>o$origin & observed$time<o$origin+14]
  activity <- lapply(o$exposed,function(p){
    r <- releases[[p]]
    c(released=any(r>bin & r<bin+14*144),recent=sum(r<=bin & r>bin-90*144))
  })
  activity <- do.call(rbind,activity)
  data.frame(target=o$target,downstream=o$exposed,shared=shared,released=activity[,1]>0,
             switched=o$exposed %in% changed,recent=activity[,2])
}))
audit <- read.csv(file.path(cohort_dir,"cohorts.csv"))
stopifnot(length(unique(sample$target))==nrow(audit),nrow(sample)==sum(audit$exposed),sum(sample$switched)==sum(audit$observed),
          all(sample$released[sample$switched]))
rates <- do.call(rbind,lapply(split(sample,sample$shared),function(x){
  data.frame(shared=x$shared[1],exposures=nrow(x),releasing=sum(x$released),switches=sum(x$switched),
             release_rate=mean(x$released),switch_rate=mean(x$switched),
             switch_given_release=mean(x$switched[x$released]))
}))
write.csv(rates,file.path(out,'cohort_rates.csv'),row.names=FALSE)
cat('Unknown personnel exposures:',sum(is.na(sample$shared)),'\n')
print(rates,row.names=FALSE)
# Compare dependents of the same new major, adjusting for recent release activity.
suppressPackageStartupMessages(library(survival))
adjust <- function(outcome,data) {
  f <- as.formula(paste(outcome,'~ shared + log1p(recent) + strata(target) + cluster(target)'))
  fit <- survival::clogit(f,data=data,method='efron')
  estimate <- coef(fit)['sharedTRUE']
  se <- sqrt(vcov(fit)['sharedTRUE','sharedTRUE'])
  data.frame(outcome=outcome,odds_ratio=exp(estimate),low=exp(estimate-1.96*se),
             high=exp(estimate+1.96*se),observations=fit$n,events=fit$nevent)
}
adjusted <- rbind(adjust('released',sample),adjust('switched',subset(sample,released)))
write.csv(adjusted,file.path(out,'cohort_within_major.csv'),row.names=FALSE)
print(adjusted,row.names=FALSE)
