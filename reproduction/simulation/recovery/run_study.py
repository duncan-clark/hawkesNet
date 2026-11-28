"""Unpenalized, full-vector maximum likelihood for recurrent graph recovery.

Run from anywhere; see DESIGN.md. Each cell is checkpointed, including failures.
"""
from pathlib import Path
import argparse, csv, hashlib, json, os, subprocess, sys, time, traceback
import concurrent.futures
from multiprocessing.util import Finalize
import numpy as np
from scipy.optimize import minimize
from engine import simulate, prefix_data, TRUTH, CS_NAMES
from motif_likelihood import MotifLikelihood

ROOT = Path(__file__).resolve().parent
HORIZONS = [100., 400., 1600.]
_TIMING = None

def serial(x):
    if isinstance(x, np.ndarray): return x.tolist()
    if isinstance(x, np.generic): return x.item()
    if isinstance(x, Path): return str(x)
    raise TypeError(type(x).__name__)

class Timing:
    def __init__(self):
        self.p = subprocess.Popen(['Rscript', '--vanilla', 'timing_server.R'], cwd=ROOT,
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=sys.stderr, text=True, bufsize=1)
        ready = self.read()
        if not ready.get('ready'): raise RuntimeError(ready)
    def read(self):
        while True:
            line = self.p.stdout.readline()
            if not line: raise RuntimeError('Timing provider exited')
            if line.startswith('{'):
                x = json.loads(line)
                if 'error' in x: raise RuntimeError(x['error'])
                return x
    def request(self, x):
        self.p.stdin.write(json.dumps(x,default=serial)+'\n'); self.p.stdin.flush()
        return self.read()
    def load(self, d, T):
        self.anchor_correction=np.asarray(d['anchor_logpmf'])+np.log(d['node_count'])
        self.motif=MotifLikelihood(d) if len(d['fe']) else None
        keys = ['times','sources','initial_degree','trigger_degree','cu','degree','cp','ha','hd','ya','yd','births','node_count']
        x = {k:d[k] for k in keys}; x.update(T=T,degree_scale=3.)
        return self.request(dict(command='load',data=x))
    def evaluate(self, par, model, details=False):
        return self.request(dict(command='evaluate',par=par,model=int(model[1]),details=details))
    def mark(self,par,family,details=False):
        r=self.motif.evaluate(par,details) if family!='PA' else self.request(dict(command='mark',par=par,family=family,details=details))
        r['loglik']+=self.anchor_correction.sum()
        if details:r['contributions']=np.asarray(r['contributions'])+self.anchor_correction
        return r
    def close(self):
        if self.p.poll() is None:
            self.p.stdin.write('quit\n'); self.p.stdin.flush(); self.p.wait(timeout=30)

def init_worker():
    # Compile the exact Rcpp engine once per worker, not once per realization.
    global _TIMING
    _TIMING = Timing()
    Finalize(_TIMING, _TIMING.close, exitpriority=10)

def spec(family,model):
    names=['mu','K','beta']+(['gamma_birth'] if model!='M0' else [])+(['gamma_change'] if model=='M2' else [])+['m_add','m_delete','m_nodes']
    names+=['theta_A','theta_D'] if family=='PA' else CS_NAMES
    positive = np.array([x in ('mu','K','beta','m_add','m_delete','m_nodes') for x in names])
    natural_bounds={'mu':(1e-4,30),'K':(1e-5,15),'beta':(.001,15),'gamma_birth':(-3,3),'gamma_change':(-3,3),
                    'm_add':(.01,20),'m_delete':(.01,20),'m_nodes':(.01,10),'theta_A':(-2,3),'theta_D':(-2,3),'alpha':(-8,8),'theta_S':(-6,6)}
    natural_bounds.update({k:(-3,3) for k in CS_NAMES})
    bounds=[tuple(np.log(natural_bounds[x])) if p else natural_bounds[x] for x,p in zip(names,positive)]
    return names,positive,bounds

def fit_cell(timing, data, family, model, T, warm=None, tight=False):
    start_time=time.perf_counter(); timing.load(data,T)
    names,positive,bounds=spec(family,model); nt=3+(model!='M0')+(model=='M2'); n=len(data['times'])
    cache={}
    def objective(x):
        key=tuple(x)
        if key not in cache:
            t=timing.evaluate(x[:nt],model)
            mr=timing.mark(x[nt:],family);ml=mr['loglik'];mg=np.asarray(mr['gradient'])
            val=-(t['loglik']+float(np.sum(ml)))
            grad=-np.concatenate([np.atleast_1d(t['gradient']),mg])
            cache.clear();cache[key]=(val,grad)
        return cache[key]
    base=dict(mu=max(n/T*.7,.05),K=.15,beta=.8,gamma_birth=.2,gamma_change=.1,
              m_add=1.,m_delete=1.,m_nodes=.8,theta_A=.5,theta_D=.5,alpha=0.,theta_S=.3)
    base.update({k:.05 for k in CS_NAMES})
    x=np.array([np.log(base[k]) if p else base[k] for k,p in zip(names,positive)])
    alt=x.copy();alt[1]=np.log(.6);alt[2]=np.log(2.)
    if model!='M0': alt[3]=-.3
    starts=[x,alt]
    if warm is not None: starts.append(warm)
    fits=[]
    for s in starts:
        f=minimize(objective,s,jac=True,method='L-BFGS-B',bounds=bounds,
            options=dict(maxiter=1200 if tight else 500,ftol=1e-15 if tight else 1e-12,gtol=1e-7 if tight else 1e-5,maxls=50 if tight else 40,maxcor=15))
        fits.append(f)
    f=min(fits,key=lambda z:z.fun); x=f.x
    _,grad=objective(x); projected=grad.copy()
    bound=np.zeros(len(x),bool)
    for i,(lo,hi) in enumerate(bounds):
        bound[i]= min(x[i]-lo,hi-x[i])<1e-4
        if x[i]<=lo+1e-6 and grad[i]>0:projected[i]=0
        if x[i]>=hi-1e-6 and grad[i]<0:projected[i]=0
    maxgrad=float(np.max(abs(projected)))
    # Observed information: finite differences of the full analytic joint score.
    hess=np.empty((len(x),len(x)))
    for j in range(len(x)):
        step=2e-4*max(1.,abs(x[j])); xp=x.copy();xm=x.copy();xp[j]+=step;xm[j]-=step
        hess[:,j]=(objective(xp)[1]-objective(xm)[1])/(2*step)
    hess=(hess+hess.T)/2; eigen=np.linalg.eigvalsh(hess)
    sevalid=bool(eigen[0]>1e-7 and eigen[-1]/eigen[0]<1e10 and not np.any(bound))
    se=np.full(len(x),np.nan); natural=np.where(positive,np.exp(x),x)
    if sevalid:
        covariance=np.linalg.inv(hess)
        se=np.sqrt(np.diag(covariance))*np.where(positive,natural,1.)
    truth=np.array([TRUTH[k] for k in names]);tx=np.where(positive,np.log(np.maximum(truth,1e-300)),truth)
    truth_nll=float(objective(tx)[0])
    converged=bool(np.isfinite(f.fun) and maxgrad<.02 and f.fun<=truth_nll+1e-4)
    return dict(parameters=names,estimate=natural,se=se,truth=truth,x=x,bound=bound,
        se_valid=sevalid,converged=converged,n_events=n,n_nodes_initial=int(data['initial_nodes']),n_nodes_final=int(data['node_count'][-1]),seconds=time.perf_counter()-start_time,
        max_projected_gradient=maxgrad,loglik=-float(f.fun),truth_loglik=-truth_nll,
        information_eigenvalues=eigen,information_condition=float(eigen[-1]/eigen[0]) if eigen[0]>0 else None,
        status='converged' if converged else 'optimization_check_failed',
        optimizer_success=bool(f.success),optimizer_message=str(f.message),
        starts=[dict(fun=float(a.fun),success=bool(a.success),message=str(a.message),nit=int(a.nit)) for a in fits])

def _job(jobargs):
    family,model,replicate,horizons,out,n_initial=jobargs
    out=Path(out)
    if all((out/f'{family}_{model}_{replicate:03d}_T{T:g}.json').exists() for T in horizons):return
    seed=30260926+100000*(family=='CS1')+10000*int(model[1])+replicate
    truth=TRUTH.copy()
    if model=='M0':truth['gamma_birth']=0.;truth['gamma_change']=0.
    data=simulate(family,model,truth,max(horizons),seed,n_nodes=n_initial)
    # Store the complete generated path once; smaller horizons use exact prefixes.
    np.savez_compressed(out/f'{family}_{model}_{replicate:03d}_path.npz',
        **{k:v for k,v in data.items() if isinstance(v,(np.ndarray,int,float,str))})
    timing=_TIMING if _TIMING is not None else Timing();warm=None
    try:
        for T in horizons:
            file=out/f'{family}_{model}_{replicate:03d}_T{T:g}.json'
            if file.exists():
                old=json.loads(file.read_text());warm=np.array(old['x']) if 'x' in old else None;continue
            d=prefix_data(data,T)
            try:
                result=fit_cell(timing,d,family,model,T,warm)
                if not result['converged']:
                    original=out/'original_attempts';original.mkdir(exist_ok=True)
                    (original/file.name).write_text(json.dumps(result,default=serial,indent=2)+'\n')
                    result=fit_cell(timing,d,family,model,T,np.array(result['x']),tight=True)
                    result['retried']=True
                if result['converged']:warm=result['x']
            except Exception as e:
                result=dict(status='exception',error=str(e),traceback=traceback.format_exc(),converged=False,n_events=len(d['times']))
            result.update(family=family,model=model,replicate=replicate,horizon=T,seed=seed)
            file.write_text(json.dumps(result,default=serial,indent=2)+'\n')
            print(f'{family} {model} replicate={replicate} T={T:g} n={result["n_events"]} {result["status"]}',flush=True)
    finally:
        if _TIMING is None:timing.close()

def job(jobargs):
    try:
        return _job(jobargs)
    except Exception as e:
        family,model,replicate,horizons,out,n_initial=jobargs
        for T in horizons:
            file=Path(out)/f'{family}_{model}_{replicate:03d}_T{T:g}.json'
            if not file.exists():
                file.write_text(json.dumps(dict(family=family,model=model,replicate=replicate,horizon=T,
                    n_events=None,status='generation_or_provider_exception',error=str(e),
                    traceback=traceback.format_exc(),converged=False),indent=2)+'\n')
        print(f'{family} {model} replicate={replicate}: {e}',flush=True)

def assemble(out):
    runs=[];estimates=[]
    for file in sorted(out.glob('*_T*.json')):
        r=json.loads(file.read_text()); keys=['family','model','replicate','horizon','n_events','converged','max_projected_gradient','seconds','status','n_nodes_initial','n_nodes_final']
        runs.append({k:r.get(k,'') for k in keys})
        for j,p in enumerate(r.get('parameters',[])):
            se=r['se'][j]; value=r['estimate'][j];truth=r['truth'][j]
            estimates.append(dict(**{k:r[k] for k in keys[:6]},parameter=p,truth=truth,estimate=value,se=se,
                 at_bound=r['bound'][j],se_valid=r['se_valid'],covered=bool(r['se_valid'] and abs(value-truth)<=1.959963984540054*se)))
    for name,rows in [('runs.csv',runs),('estimates.csv',estimates)]:
        if rows:
            with (out/name).open('w') as f:
                w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser();p.add_argument('--replicates',type=int,default=100);p.add_argument('--workers',type=int,default=4)
    p.add_argument('--horizons',type=float,nargs='+',default=HORIZONS);p.add_argument('--output',required=True)
    p.add_argument('--families',nargs='+',default=['PA','CS1']);p.add_argument('--models',nargs='+',default=['M0','M1','M2'])
    p.add_argument('--initial-nodes',type=int,default=100)
    p.add_argument('--report-only',action='store_true');a=p.parse_args();out=Path(a.output)
    out=out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if not a.report_only:
        sources = [ROOT / name for name in (
            'engine.py', 'motif_likelihood.py', 'run_study.py',
            'timing_server.R', 'mark_engine.cpp', 'timing_engine.cpp',
        )]
        manifest=dict(truth=TRUTH,horizons=a.horizons,replicates=a.replicates,families=a.families,models=a.models,
            n_nodes=a.initial_nodes,node_birth_mean=1.,degree_scale=3,motif_scales=[1,6,18],baseline='constant shape; level estimated',penalty=0,deadtime=0,
            objective='single full-vector joint conditional log likelihood',se='inverse observed information; no pseudoinverse',
            event_count='random, never a stopping rule',seed_rule='30260926 + 100000*(CS1) + 10000*model_number + replicate',
            initial_edge_probability=3/(a.initial_nodes-1),initial_event_history='empty',source_law='0.9 repeat previous anchor + 0.1 uniform among nodes after births; first anchor uniform',repeat_probability=.9,topology_feature='indicator(degree >= 3)',
            support='nonempty unordered additions/deletions to the selected undirected incident edges; no self loops',
            bounds_optimizer_scale={f'{f}_{m}':dict(zip(spec(f,m)[0],spec(f,m)[2])) for f in a.families for m in a.models},
            optimizer=dict(method='L-BFGS-B',maxiter=500,ftol=1e-12,gtol=1e-5,maxls=40,maxcor=15,retry_maxiter=1200,retry_ftol=1e-15,retry_gtol=1e-7),
            acceptance=dict(max_projected_gradient=.02,truth_objective_tolerance=.0001),
            information=dict(difference_step=.0002,min_eigenvalue=1e-7,max_condition_number=1e10,bound_tolerance=.0001),
            source_sha256={s.name:hashlib.sha256(s.read_bytes()).hexdigest() for s in sources})
        mf=out/'MANIFEST.json'
        if mf.exists():
            old=json.loads(mf.read_text())
            # Replications may be extended, but model/estimation settings cannot change silently.
            compare=json.loads(json.dumps(manifest));compare.pop('replicates')
            old_compare=dict(old);old_compare.pop('replicates',None)
            if compare!=old_compare or a.replicates<old['replicates']:
                raise ValueError('Incompatible existing manifest. Use a new output directory.')
        (out/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
        jobs=[(f,m,r,sorted(a.horizons),str(out),a.initial_nodes) for f in a.families for m in a.models for r in range(1,a.replicates+1)]
        try:
            with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers,initializer=init_worker) as pool:
                list(pool.map(job,jobs))
        finally:
            assemble(out)
    assemble(out)

if __name__=='__main__':main()
