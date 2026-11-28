"""Growing undirected graph with Poisson births and exact collapsed edge updates."""
import math,time
import numpy as np
from scipy.special import gammaln

def _rates(log_weights, present, means):
    rates = np.zeros(len(present), dtype=float)
    for eligible, mean in ((~present, means[0]), (present, means[1])):
        if np.any(eligible):
            x = log_weights[eligible]
            w = np.exp(x - np.max(x))
            rates[eligible] = mean * w / w.sum()
    return rates


def sample_nonempty(rates, rng):
    """Draw independent collapsed-Poisson indicators conditioned nonempty.

    A first selected cell is an exact computational device. Its index is not
    included in the observed mark or its probability; the final PMF is the
    symmetric product Bernoulli law divided by 1-exp(-sum(rates)).
    """
    rates = np.asarray(rates, dtype=float)
    if rates.ndim != 1 or not len(rates) or np.any(rates < 0) or not np.isfinite(rates).all() or rates.sum() <= 0:
        raise ValueError('Require finite nonnegative rates with positive total')
    inclusion = -np.expm1(-rates)
    previous = np.r_[0., np.cumsum(rates[:-1])]
    first_mass = inclusion * np.exp(-previous)
    first = int(rng.choice(len(rates), p=first_mass / first_mass.sum()))
    selected = np.zeros(len(rates), dtype=bool)
    selected[first] = True
    if first + 1 < len(rates):
        selected[first + 1:] = rng.random(len(rates) - first - 1) < inclusion[first + 1:]
    return selected


TRUTH=dict(mu=2.,K=.25,beta=1.,gamma_birth=.7,gamma_change=1.2,m_add=2.,m_delete=2.,m_nodes=1.,theta_A=.8,theta_D=.4,theta_AT=.6,theta_A2=.3,theta_A3=-.15,theta_DT=.4,theta_D2=.2,theta_D3=-.1)

CS_NAMES=['theta_AT','theta_A2','theta_A3','theta_DT','theta_D2','theta_D3']
SCALES=np.array([1.,6.,18.])
def zvalue(d):return np.asarray(d>=3,dtype=float)
def features(rows,u,targets,present):
 du=len(rows[u]); dv=np.array([len(rows[v]) for v in targets])
 common=np.array([len(rows[u]&rows[v]) for v in targets])
 # Exact signed changes in triangle and undirected k-star counts.
 s2=np.where(present,-(du+dv-2),du+dv)
 choose2=lambda d:d*(d-1)/2.
 s3=np.where(present,-(choose2(du-1)+choose2(dv-1)),choose2(du)+choose2(dv))
 return np.column_stack([np.where(present,-common,common),s2,s3])/SCALES

def logweights(family,degree,present,truth,x=None):
 if family=='PA':return np.where(present,truth['theta_D'],truth['theta_A'])*np.log1p(degree)
 co=np.array([truth[k] for k in CS_NAMES]).reshape(2,3)
 return np.sum(x*co[present.astype(int)],axis=1)

def simulate(family,model,truth,T,seed,n_nodes=100,repeat_probability=.9):
 began=time.perf_counter();initial_seed,process_seed=np.random.SeedSequence(seed).spawn(2)
 irng=np.random.default_rng(initial_seed);rng=np.random.default_rng(process_seed)
 g=irng.random((n_nodes,n_nodes))<3/(n_nodes-1);g=np.triu(g,1);g=g|g.T
 rows=[set(np.flatnonzero(row).tolist()) for row in g]
 degree=g.sum(0).astype(int);initial=degree.copy();q=np.zeros(n_nodes)
 fx=[];fh=[];fy=[];fp=[0];fe=[];fo=[]
 anchor_lp=[]
 times=[];sources=[];born=[];sizes=[];trdeg=[];cp=[0];cu=[];changed_degree=[];ha=[];hd=[];ya=[];yd=[];lp=[];intensities=[];edges=[];ep=[0]
 gb=0. if model=='M0' else truth['gamma_birth'];gc=truth['gamma_change'] if model=='M2' else 0.;t=0.;proposals=0
 while t<T:
  weighted=float(q@np.exp(gc*zvalue(degree))) if model=='M2' else float(q.sum())
  bound=truth['mu']+truth['K']*weighted;dt=float(rng.exponential(1/bound))
  if t+dt>=T:break
  q*=math.exp(-truth['beta']*dt);t+=dt;proposals+=1
  rate=truth['mu']+truth['K']*weighted*math.exp(-truth['beta']*dt)
  if rng.random()>rate/bound:continue
  b=int(rng.poisson(truth['m_nodes']));n=len(rows)+b
  rows.extend(set() for _ in range(b));degree=np.pad(degree,(0,b));q=np.pad(q,(0,b))
  repeat=bool(sources) and rng.random()<repeat_probability
  u=int(sources[-1]) if repeat else int(rng.integers(n))
  pu=(1-repeat_probability)/n+(repeat_probability if sources and u==sources[-1] else 0) if sources else 1/n
  anchor_lp.append(math.log(pu))
  targets=np.r_[0:u,u+1:n];present=np.zeros(n-1,bool)
  if rows[u]:present[np.searchsorted(targets,list(rows[u]))]=True
  d=degree[targets];x=features(rows,u,targets,present) if family!='PA' else None
  lw=logweights(family,d,present,truth,x);rates=_rates(lw,present,[truth['m_add'],truth['m_delete']])
  selected=sample_nonempty(rates,rng)
  lq=float(np.log(-np.expm1(-rates[selected])).sum()-rates[~selected].sum()-np.log(-np.expm1(-rates.sum()))+math.log(pu))
  lq+=b*math.log(truth['m_nodes'])-truth['m_nodes']-gammaln(b+1)
  for store,mask in [(ha,~present),(hd,present),(ya,selected&~present),(yd,selected&present)]:store.append(np.bincount(d[mask]))
  if family!='PA':
   for o in range(2):
    mask=present if o else ~present
    if not np.any(mask):continue
    xx,inv,counts=np.unique(x[mask],axis=0,return_inverse=True,return_counts=True)
    fx.extend(xx);fh.extend(counts);fy.extend(np.bincount(inv,weights=selected[mask],minlength=len(xx)))
    fp.append(len(fx));fe.append(len(times));fo.append(o)
  changed=targets[selected];degree[changed]+=np.where(present[selected],-1,1)
  degree[u]+=int(np.sum(np.where(present[selected],-1,1)))
  for v,was_present in zip(changed,present[selected]):
   if was_present:rows[u].remove(int(v));rows[v].remove(u)
   else:rows[u].add(int(v));rows[v].add(u)
  times.append(t);sources.append(u);born.append(b);sizes.append(n);trdeg.append(int(degree[u]));lp.append(lq);intensities.append(rate)
  allchanged=np.r_[changed,u]
  cu.extend(allchanged);changed_degree.extend(degree[allchanged]);cp.append(len(cu))
  edges.extend(changed);ep.append(len(edges))
  q[u]+=math.exp((gb-gc)*zvalue(degree[u]))
 width=max([len(x) for a in [ha,hd,ya,yd] for x in a],default=1)
 def hist(a):
  out=np.zeros((len(a),width),np.int32)
  for i,x in enumerate(a):out[i,:len(x)]=x
  return out
 out=dict(times=np.array(times),sources=np.array(sources,dtype=np.int32),births=np.array(born,dtype=np.int32),node_count=np.array(sizes,dtype=np.int32),trigger_degree=np.array(trdeg),cp=np.array(cp),cu=np.array(cu,dtype=np.int32),degree=np.array(changed_degree),initial_degree=np.pad(initial,(0,len(rows)-n_nodes)),initial_edges=np.array(np.nonzero(g)).T,initial_nodes=n_nodes,ha=hist(ha),hd=hist(hd),ya=hist(ya),yd=hist(yd),generated_logpmf=np.array(lp),event_ground_intensity=np.array(intensities),horizon=T,seed=seed,final_edges=np.array([(u,v) for u,row in enumerate(rows) for v in row],dtype=np.int32),simulation_seconds=time.perf_counter()-began,proposals=proposals)
 out.update(anchor_logpmf=np.asarray(anchor_lp),repeat_probability=repeat_probability)
 out.update(fx=np.asarray(fx).reshape(-1,3),fh=np.asarray(fh),fy=np.asarray(fy),fp=np.asarray(fp),fe=np.asarray(fe),fo=np.asarray(fo))
 assert np.array_equal(out['ha'].sum(1)+out['hd'].sum(1),out['node_count']-1)
 assert np.all(out['ya'].sum(1)+out['yd'].sum(1)>0)
 assert sum(len(row) for row in rows)==degree.sum()
 return out

def prefix_data(d,T):
 n=int(np.searchsorted(d['times'],T));out=dict(d)
 for k in ['times','sources','births','node_count','trigger_degree','ha','hd','ya','yd','generated_logpmf','event_ground_intensity','anchor_logpmf']:out[k]=d[k][:n]
 out['cp']=d['cp'][:n+1]
 for k in ['cu','degree']:out[k]=d[k][:int(out['cp'][-1])]
 size=int(out['node_count'][-1]) if n else d['initial_nodes'];out['initial_degree']=d['initial_degree'][:size]
 ng=int(np.searchsorted(d['fe'],n));end=int(d['fp'][ng])
 for k in ['fx','fh','fy']:out[k]=d[k][:end]
 for k in ['fe','fo']:out[k]=d[k][:ng]
 out['fp']=d['fp'][:ng+1]
 out.pop('final_edges',None);out['horizon']=T
 return out
