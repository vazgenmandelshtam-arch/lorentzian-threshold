import csv,math
from pathlib import Path
D=Path(__file__).resolve().parent
f=lambda x: list(csv.DictReader(open(D/x)))
phase=f('phase_eigenvalues.csv')
orig=f('original_ode_eigenvalues.csv')
bprev=list(csv.DictReader(open(D/'prior_v5_B.csv')))
B={(float(r['g']),int(r['sigma'])):float(r['B']) for r in bprev}
for file in [D/'prior_v3_B.csv']:
 if Path(file).exists():
  for r in csv.DictReader(open(file)):
   B[(float(r['g']),int(r['sigma']))]=float(r['B'])
R={(float(x['g']),x['parity'],int(x['n'])):x for x in phase}
rows=[]
for a in orig:
 g=float(a['g']);par=a['parity'];n=int(a['n']);s=int(par=='odd'); p=float(a['p_original']);p0=float(a['p0']);pa=float(R[g,par,n]['p_phase'])
 A=g/(4*(g-.25)*(g+.75));valB=B.get((g,s))
 logcor=math.log(p/p0)
 predA=p0*math.exp(A*p0*p0*math.log(p0))
 predAB=p0*math.exp(A*p0*p0*math.log(p0)+valB*p0*p0) if valB is not None else float('nan')
 def relerr(z): return abs(z-p)/p
 rows.append(dict(g=g,parity=par,n=n,p0=p0,p_original=p,p_phase=pa,relative_difference=abs(pa-p)/p,relative_error_leading=relerr(p0),relative_error_A=relerr(predA),relative_error_AB=relerr(predAB),B_analytic=valB, B_numerical=(logcor-A*p0*p0*math.log(p0))/p0**2, scaled_remainder=abs(math.log(p/p0)-A*p0*p0*math.log(p0)-(valB or 0)*p0*p0)/(p0**3*(1+abs(math.log(p0)))) if valB is not None else float('nan')))
with open(D/'comparison.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print('Pair count',len(rows),'max rel 2 solver difference',max(r['relative_difference'] for r in rows))
for g,par in [(1.,'even'),(1.,'odd'),(1.5,'even'),(1.5,'odd'),(5.,'even'),(5.,'odd')]:
 for a in rows:
  if a['g']==g and a['parity']==par:
   print(f"g={g}, {par} n={a['n']}, errors [lead,A,A+B]={a['relative_error_leading']:.3e}, {a['relative_error_A']:.3e}, {a['relative_error_AB']:.3e} ; scaled R={a['scaled_remainder']:.4g}")
