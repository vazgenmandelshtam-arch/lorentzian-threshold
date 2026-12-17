#!/usr/bin/env python3
"""Independent check in the ORIGINAL wavefunction psi(u), with x=log(1+u).
No sqrt(cosh t) Liouville form or Prüfer phase. Uses WKB boundary at Y/p.
The eigenvalue solver does not read/use A or B coefficients.
"""
import csv,math
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from independent_phase_solver import leading

def boundary_logpsi_x(p,g,Y):
    u=Y/p
    k=math.sqrt(p*p-g/(1+u*u))
    kp=g*u/((1+u*u)**2*k)
    return -(1+u)*(k+0.5*kp/k)

def original_residual(p,g,parity,Y=32,rtol=2e-12):
    xm=math.log1p(Y/p)
    def rhs(x, y):
        eu=math.exp(x);u=eu-1
        V=g/(1+u*u)
        return [y[1],y[1]-eu*eu*(V-p*p)*y[0]]
    sol=solve_ivp(rhs,(xm,0),[1.,boundary_logpsi_x(p,g,Y)],method='DOP853',rtol=rtol,atol=rtol*1e-2,max_step=0.07)
    if not sol.success: raise RuntimeError(sol.message)
    psi,dpsi=sol.y[:,-1]
    # scale residual to avoid huge leading exp(Y)
    den=math.hypot(psi,dpsi)
    return (dpsi if parity=='even' else psi)/den

def root(g,parity,n,Y=32):
    p0=leading(g,parity,n)
    width=0.002
    for j in range(16):
        lo=max(p0*(1-width),p0*0.15); hi=p0*(1+width)
        if original_residual(lo,g,parity,Y)*original_residual(hi,g,parity,Y)<0:break
        width*=1.75
    else:raise ValueError(f'no bracket: {g} {parity} {n}')
    return brentq(lambda p:original_residual(p,g,parity,Y),lo,hi,xtol=1e-17,rtol=2e-14)

if __name__=='__main__':
    rows=[]
    for g in [1.,1.5,2.5,5.]:
        for parity in ['even','odd']:
            for n in ([1,2] if g<=1.5 else [2,3,4]):
                p0=leading(g,parity,n)
                p=root(g,parity,n,Y=30)
                p2=root(g,parity,n,Y=46)
                rows.append(dict(g=g,parity=parity,n=n,p0=p0,p_original=p,p_original_Y46=p2,cutoff_relative_change=(p2-p)/p))
                print(f'original g={g} {parity} n={n}: p={p:.15g} cutoff_d={(p2-p)/p:.3g}',flush=True)
    f=Path(__file__).with_name('original_ode_eigenvalues.csv')
    with f.open('w') as fd:
        w=csv.DictWriter(fd,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print('Saved',f)
