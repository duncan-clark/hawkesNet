# Exact continuous-time timing likelihood, using the audited application engine.
library(jsonlite)
compile_cache <- Sys.getenv("HAWKES_SIM_COMPILE_CACHE", tempdir())
Rcpp::sourceCpp("timing_engine.cpp", cacheDir = compile_cache)
Rcpp::sourceCpp("mark_engine.cpp", cacheDir = compile_cache)
if (identical(commandArgs(TRUE), "--compile")) quit(save = "no")
emit <- function(x) {cat(toJSON(x,auto_unbox=TRUE,digits=16,null='null'),'\n');flush.console()}
emit(list(ready=TRUE))
input <- file('stdin',open='r')
repeat {
 line <- readLines(input,n=1,warn=FALSE)
 if(!length(line)||line=='quit')break
 tryCatch({
  req <- fromJSON(line)
  if(req$command=='load') {
   d<-req$data; n<-length(d$times); scale<-d$degree_scale
   dat<-list(times=as.numeric(d$times),types=rep(0L,n),
    initial=as.numeric(as.numeric(d$initial_degree)>=3),
    tu=as.integer(d$sources),ts=rep(0L,n),tw=rep(1,n),
    tz=as.numeric(as.numeric(d$trigger_degree)>=3),tp=as.integer(0:n),
    cu=as.integer(d$cu),cz=as.numeric(as.numeric(d$degree)>=3),cp=as.integer(d$cp),
    S=1L,delta=0)
   markdat<-list(ha=as.matrix(d$ha),hd=as.matrix(d$hd),ya=as.matrix(d$ya),yd=as.matrix(d$yd),births=as.integer(d$births),node_count=as.integer(d$node_count))
   horizon<-d$T; exposure<-diff(c(0,dat$times,horizon)); baseline<-rep(1,n)
   emit(list(loaded=n))
  } else if(req$command=='mark') {
   emit(growing_marks(markdat,as.numeric(req$par),req$family,isTRUE(req$details)))
  } else {
   x<-nested_evaluate(dat,as.numeric(req$par),as.integer(req$model),0,horizon,baseline,exposure,isTRUE(req$details))
   emit(x)
  }
 },error=function(e)emit(list(error=conditionMessage(e))))
}
close(input)
