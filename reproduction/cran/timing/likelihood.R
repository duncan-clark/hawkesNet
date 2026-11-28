# Calendar Hawkes likelihood shared by the hourly and width-sensitivity fits.
layout <- function(model, kernels = NULL) {
  base_model <- sub('_(shared|split)$','',model)
  type <- if(endsWith(model,'_shared'))hawkesNet:::.cran_type_amplitudes else
    if(endsWith(model,'_split'))hawkesNet:::.cran_kernel_type_amplitudes else character()
  k <- if (model == 'Poisson') 0L else if (model == 'one') 1L else kernels
  amp <- c(switch(base_model,batch='delta',M1=c('gamma_B','delta'),M2=c('gamma_B','gamma_Delta','delta'),character()),type)
  list(k=k,base_model=base_model,type=type,alpha=seq_len(k)+1,tau=seq_len(k)+1+k,
       amp=1+2*k+seq_along(amp),phase=1+2*k+length(amp)+1:2,
       names=c('log_mu',if(k==1)'log_alpha_short' else if(k==2)c('log_alpha_short','log_alpha_long'),
         if(k==1)'log_tau_short' else if(k==2)c('log_tau_short','log_tau_long'),
         amp,'log_break','log_reopening'))
}
fit_eval <- function(p, info, model, details = TRUE, only = NULL) {
  l <- layout(model, info$kernels)
  z <- unname(p[l$amp])
  a <- switch(l$base_model,batch=c(0,z),M1=z,M2=z,c(0,0))
  alpha <- p[l$alpha]
  if(!is.null(only))alpha[-only] <- -1000
  w <- c(1,exp(p[l$phase]))
  hawkesNet:::cran_timing_native(info$x,c(p[1],alpha,a),exp(-p[l$tau]),rep(1L,l$k),
         if(l$base_model=='M2')2L else 1L,FALSE,FALSE,log(4),info$beg,info$end,
         info$base*w[info$phase],drop(info$exposure%*%w),details,info$end_base*w[info$end_phase])
}
score <- function(p, info, model) {
  l <- layout(model, info$kernels)
  y <- fit_eval(p,info,model)
  g <- numeric(length(p))
  n1 <- 1+l$k
  g[seq_len(n1)] <- y$gradient[seq_len(n1)]
  if(length(l$amp))g[l$amp] <- if(l$base_model=='batch')y$gradient[-seq_len(n1+1L)] else y$gradient[-seq_len(n1)]
  ix <- info$take
  for(j in seq_along(l$phase)){
    k <- j+1L
    take <- ix & info$phase==k
    g[l$phase[j]] <- exp(p[1]+p[l$phase[j]])*
      (sum(info$base[take]/y$intensity[take])-sum(info$exposure[,k]))
  }
  for(j in l$tau){
    h <- numeric(length(p)); h[j] <- 1e-5
    g[j] <- (fit_eval(p+h,info,model,FALSE)$loglik-fit_eval(p-h,info,model,FALSE)$loglik)/(2e-5)
  }
  list(value=y$loglik,gradient=g)
}
fit_clock <- function(model, info, p) {
  l <- layout(model, info$kernels)
  lo <- setNames(rep(-Inf,length(p)),l$names); hi <- -lo
  lo[1]<-log(.001);hi[1]<-log(50)
  lo[l$alpha]<-log(1e-8);hi[l$alpha]<-log(5)
  lo[l$tau]<-c(log(1/144),0)[seq_len(l$k)]
  hi[l$tau]<-if(l$k==1)log(100)else c(0,log(100))[seq_len(l$k)]
  lo[l$phase]<-log(1e-4);hi[l$phase]<-log(50)
  for(n in intersect(names(lo),c('gamma_B','gamma_Delta','delta'))){
    lo[n] <- c(gamma_B=-2,gamma_Delta=-10,delta=-1)[n]
    hi[n] <- c(gamma_B=2,gamma_Delta=10,delta=2)[n]
  }
  lo[l$type]<- -8;hi[l$type]<- 3
  N <- sum(info$take)
  cache <- NULL; last <- NULL
  f <- function(p){
    if(!identical(p,last)){cache <<- score(p,info,model); last <<- p}
    cache
  }
  a <- optim(p,function(p)-f(p)$value/N,function(p)-f(p)$gradient/N,
    method='L-BFGS-B',lower=lo,upper=hi,control=list(maxit=400,factr=50,pgtol=1e-8))
  p <- a$par
  g <- f(p)$gradient/N
  g[(p<=lo+1e-5 & g<0)|(p>=hi-1e-5 & g>0)]<-0
  if (max(abs(g)) >= 2e-5) stop('Projected score above tolerance for ', model)
  list(parameters=p,loglik=f(p)$value,projected=max(abs(g)),lower=lo,upper=hi)
}
