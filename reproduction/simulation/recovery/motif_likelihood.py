"""Exact grouped CS-1 likelihood and analytic score; no candidate subsampling."""
import numpy as np
from scipy.special import gammaln
class MotifLikelihood:
 def __init__(self,d):
  self.x=d['fx'];self.h=d['fh'];self.y=d['fy'];self.starts=d['fp'][:-1].astype(int)
  self.ev=d['fe'].astype(int);self.op=d['fo'].astype(int)
  self.group=np.repeat(np.arange(len(self.ev)),np.diff(d['fp']).astype(int))
  self.birth=d['births'];self.nodes=d['node_count'];self.n=len(self.birth)
 def evaluate(self,par,details=False):
  m=np.exp(par[:3]);coef=np.asarray(par[3:]).reshape(2,3)
  lw=np.sum(self.x*coef[self.op[self.group]],axis=1)
  peak=np.maximum.reduceat(lw,self.starts)
  w=self.h*np.exp(lw-peak[self.group]);den=np.add.reduceat(w,self.starts)
  lr=par[self.op[self.group]]+lw-peak[self.group]-np.log(den[self.group]);r=np.exp(lr)
  # log(expm1(r)) and derivative with respect to log r.
  tiny=r<1e-5;lt=np.empty_like(r);F=np.empty_like(r)
  lt[tiny]=lr[tiny]+r[tiny]/2+r[tiny]**2/24;F[tiny]=1+r[tiny]/2+r[tiny]**2/12
  rr=r[~tiny];lt[~tiny]=rr+np.log(-np.expm1(-rr));F[~tiny]=rr/(-np.expm1(-rr))
  H=np.bincount(self.ev,weights=m[self.op],minlength=self.n)
  ll=self.birth*par[2]-m[2]-gammaln(self.birth+1)-np.log(self.nodes)-H-np.log(-np.expm1(-H))
  ll+=np.bincount(self.ev,weights=np.add.reduceat(self.y*lt,self.starts),minlength=self.n)
  corr=np.exp(-H)/(-np.expm1(-H));grad=np.zeros(9);grad[2]=np.sum(self.birth-m[2])
  sf=np.add.reduceat(self.y*F,self.starts)
  for o in range(2):
   mask=self.op==o
   grad[o]=np.sum(sf[mask]-m[o]*(1+corr[self.ev[mask]]))
   ex=np.add.reduceat(w[:,None]*self.x,self.starts,axis=0)/den[:,None]
   z=self.y[:,None]*F[:,None]*(self.x-ex[self.group])
   grad[3+o*3:6+o*3]=z[self.op[self.group]==o].sum(axis=0)
  out=dict(loglik=float(ll.sum()),gradient=grad)
  if details:out['contributions']=ll
  return out
