#!/usr/bin/env Rscript
# Reproduce every figure from the saved fits; do not alter or refit any run.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
out <- normalizePath(args[1], mustWork=TRUE)
d <- read.csv(file.path(out, 'estimates.csv'))
runs <- read.csv(file.path(out, 'runs.csv'))
d$converged <- tolower(as.character(d$converged)) == 'true'
d$error <- d$estimate-d$truth
ok <- d[d$converged & is.finite(d$error), ]
stopifnot(!anyDuplicated(d[c('family','model','replicate','horizon','parameter')]))
r <- aggregate(error~family+model+horizon+parameter, ok, function(x)sqrt(mean(x^2)))
names(r)[names(r)=='error'] <- 'RMSE'
horizons <- sort(unique(d$horizon))
labels <- c(mu='Baseline: mu', K='Excitation: K', beta='Decay: beta',
 gamma_birth='Trigger topology: gamma[B]', gamma_change='Later topology: gamma[Delta]',
 m_nodes='Birth mean: nu', m_add='Addition mean: m[A]', m_delete='Deletion mean: m[D]',
 theta_A='Addition popularity: theta[A]', theta_D='Deletion popularity: theta[D]',
 alpha='CS intercept: alpha', theta_S='CS two-star effect: theta[S]')
# Plain-language labels and mathematical symbols, avoiding code-variable labels.
math_labels <- c(mu="'Baseline: '~mu",K="'Excitation: '~K",beta="'Decay: '~beta",
 gamma_birth="'Trigger topology: '~gamma[B]",gamma_change="'Later topology: '~gamma[Delta]",
 m_nodes="'Birth mean: '~nu",m_add="'Addition attempts: '~m[A]",m_delete="'Deletion attempts: '~m[D]",
 theta_A="'Addition popularity: '~theta[A]",theta_D="'Deletion popularity: '~theta[D]",
 theta_AT="'Add triangles: '~theta[A*','*T]",theta_A2="'Add two-stars: '~theta[A*','*2]",theta_A3="'Add three-stars: '~theta[A*','*3]",
 theta_DT="'Delete triangles: '~theta[D*','*T]",theta_D2="'Delete two-stars: '~theta[D*','*2]",theta_D3="'Delete three-stars: '~theta[D*','*3]")
family_labels <- c(PA='PA',CS1='CS-1')
style <- theme_minimal(base_size=10,base_family='sans') + theme(
 panel.grid.minor=element_blank(),panel.grid.major=element_line(colour='#E6E6E6',linewidth=.3),
 strip.text=element_text(size=10),legend.position='bottom',legend.title=element_blank(),
 axis.title=element_text(size=10),axis.text=element_text(size=9),
 panel.spacing=grid::unit(.9,'lines'),
 plot.margin=margin(6,8,6,6))
saveplot <- function(p,name,w=7.4,h=5.4){
 ggsave(file.path(out,paste0('sim_',name,'.pdf')),p,width=w,height=h,bg='white',useDingbats=FALSE)
}
decorate <- function(x,pars){
 x$parameter <- factor(x$parameter,levels=pars)
 x$model <- factor(x$model,levels=c('M0','M1','M2'))
 x$window <- factor(x$horizon,levels=horizons)
 x$family_label <- factor(family_labels[x$family],levels=c('PA','CS-1'))
 x
}
box_base <- function(z){
 truth <- unique(z[c('parameter','truth','family_label')])
 model_order <- levels(z$model)
 ggplot(z,aes(window,estimate,group=interaction(window,model))) +
  geom_boxplot(aes(fill=model),position=position_dodge(width=.78),width=.66,
   outlier.shape=NA,alpha=.35,linewidth=.35) +
  geom_point(aes(colour=model),position=position_jitterdodge(jitter.width=.12,
   dodge.width=.78,seed=20260925),alpha=.23,size=.5,show.legend=FALSE) +
  geom_hline(data=truth,aes(yintercept=truth),inherit.aes=FALSE,
   linetype='dashed',linewidth=.5) +
  scale_fill_discrete(limits=model_order,breaks=intersect(model_order,z$model)) +
  scale_colour_discrete(limits=model_order) +
  labs(x='Observation horizon, T',y='Parameter estimate',fill=NULL) + style
}
for(family in c('PA','CS1')){
 pars <- c('m_nodes','m_add','m_delete',if(family=='PA')c('theta_A','theta_D') else c('theta_AT','theta_A2','theta_A3','theta_DT','theta_D2','theta_D3'))
 z <- decorate(ok[ok$family==family & ok$parameter%in%pars,],pars)
 p <- box_base(z) + facet_wrap(~parameter,scales='free_y',ncol=3,
   labeller=as_labeller(math_labels,label_parsed))
 saveplot(p,paste0('boxplots_marks_',family),7.4,if(family=='PA')5.4 else 7.6)
}
timing <- c('mu','K','beta','gamma_birth','gamma_change')
for(block in c('timing','marks')){
 pars <- if(block=='timing')timing else c('m_nodes','m_add','m_delete','theta_A','theta_D','theta_AT','theta_A2','theta_A3','theta_DT','theta_D2','theta_D3')
 z <- decorate(r[r$parameter%in%pars,],pars)
 p <- ggplot(z,aes(horizon,RMSE,colour=family,linetype=model,shape=model,
    group=interaction(family,model))) + geom_line(linewidth=.55) + geom_point(size=1.8) +
  facet_wrap(~parameter,scales='free_y',ncol=3,labeller=as_labeller(math_labels,label_parsed)) +
  scale_x_log10(breaks=horizons,labels=horizons) +
  scale_y_continuous(limits=c(0,NA),expand=expansion(mult=c(.02,.08))) +
  scale_colour_discrete(limits=names(family_labels),labels=family_labels) +
  scale_shape_manual(values=c(M0=16,M1=17,M2=15)) +
  labs(x='Observation horizon, T (log scale)',y='Root mean squared error') + style
 saveplot(p,paste0('rmse_',block),7.4,if(block=='timing')5.4 else 9)
}
for(block in c('timing','feedback')){
 pars <- if(block=='timing')timing[1:3] else timing[4:5]
 z <- decorate(ok[ok$parameter%in%pars,],pars)
 p <- box_base(z) + facet_grid(parameter~family_label,scales='free_y',
   labeller=labeller(parameter=as_labeller(math_labels,label_parsed)))
 if(block=='feedback'){
  bounds <- unique(z[c('parameter','family_label')]);bounds <- rbind(transform(bounds,y=-3),transform(bounds,y=3))
  p <- p + geom_hline(data=bounds,aes(yintercept=y),inherit.aes=FALSE,
   colour='#777777',linetype='dotted',linewidth=.35)
 }
 saveplot(p,paste0('boxplots_',block),7.4,if(block=='timing')7 else 5.4)
}
runs$family <- factor(runs$family, levels=names(family_labels))
p <- ggplot(runs,aes(factor(horizon),n_nodes_final,fill=family)) + geom_boxplot(outlier.alpha=.3,linewidth=.35) +
 facet_wrap(~model,nrow=1) + scale_fill_discrete(limits=names(family_labels),labels=family_labels) +
 labs(x='Observation horizon, T',y='Nodes at the endpoint') + style
saveplot(p,'network_size',7.4,3.4)
