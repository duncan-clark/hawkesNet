"""Retain and retry numerical failures and violations of the nested timing check."""
from pathlib import Path
import argparse
import csv,json,numpy as np
from run_study import Timing,fit_cell,serial,assemble
from engine import prefix_data
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('output', type=Path)
OUT = parser.parse_args().output.resolve()
p=Timing();changes=[]
try:
 benchmarks={}
 if (OUT/'timing_benchmarks.csv').exists():
  for r in csv.DictReader((OUT/'timing_benchmarks.csv').open()):benchmarks[(r['family'],r['generating_model'],int(r['rep']),float(r['horizon']))]=r
 for path in sorted(OUT.glob('*_T*.json')):
  r=json.loads(path.read_text());key=(r['family'],r['model'],r['replicate'],r['horizon']);b=benchmarks.get(key)
  nested=b and b.get('primary_minus_hawkes') and float(b['primary_minus_hawkes'])<-.0001
  if r.get('converged') and not nested:continue
  if 'x' not in r:raise RuntimeError(f'Cannot automatically warm-start exception {path}')
  folder=OUT/'benchmark_retries';folder.mkdir(exist_ok=True)
  dest=folder/path.name
  if dest.exists():raise RuntimeError(f'Repeated retry needs investigation: {dest}')
  dest.write_text(json.dumps(r,indent=2)+'\n')
  d=prefix_data(dict(np.load(OUT/f'{r["family"]}_{r["model"]}_{r["replicate"]:03d}_path.npz')),r['horizon'])
  warm=np.array(r['x']);nt=3+(r['model']!='M0')+(r['model']=='M2')
  if nested:
   warm[:3]=np.log([float(b[k]) for k in ['mu','K','beta']]);warm[3:nt]=0.
  rr=fit_cell(p,d,r['family'],r['model'],r['horizon'],warm,tight=True)
  rr.update({k:r[k] for k in ['family','model','replicate','horizon','seed']});rr['benchmark_retry']=bool(nested);rr['original_retried']=r.get('retried',False)
  path.write_text(json.dumps(rr,default=serial,indent=2)+'\n');changes.append(dict(file=path.name,old_loglik=r.get('loglik'),new_loglik=rr['loglik'],passed=rr['converged']))
  print(path.name,rr['converged'],flush=True)
finally:p.close()
assemble(OUT);(OUT/'RETRY_AUDIT.json').write_text(json.dumps(changes,indent=2)+'\n')
