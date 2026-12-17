#!/usr/bin/env python3
"""Independent Prüfer-phase shooting, no Bessel, no stored eigenspectrum.
Find negative eigenvalues of -d²/du² -g/(1+u²) by integrating the
Riccati/Prüfer phase in t=asinh(u) from a WKB exponential tail to t=0.
The B coefficient is *never* used in finding roots.
"""
import math, csv
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

mp.mp.dps=45

def leading(g, parity, n):
    s=math.sqrt(g-0.25)
    # phase branch follows g continuously from g=0.25
    ss=np.linspace(0.00001,s,max(200, int(s*150)))
    phase=[]
    sigma=0 if parity=='even' else 1
    for ss_i in ss:
        z=mp.mpc(0, float(ss_i))
        a=(mp.gamma(sigma+mp.mpf('0.5'))*mp.gamma(-z)
           /(mp.gamma((sigma-mp.mpf('0.5')-z)/2)*mp.gamma((sigma+mp.mpf('1.5')-z)/2)))
        Q=mp.conj(a)/a * mp.gamma(z)/mp.gamma(-z)
        phase.append(float(mp.arg(Q)))
    th=float(np.unwrap(phase)[-1]/2) - (math.pi if sigma else 0)
    return 2*math.exp((th-math.pi*n)/s)

def boundary_log_v(p,g,Y):
    umax=Y/p
    k=math.sqrt(p*p-g/(1+umax*umax))
    kprime=g*umax/((1+umax*umax)**2*k)
    return -math.hypot(1,umax)*(k+0.5*kprime/k)-0.5*umax/math.hypot(1,umax)

def phase_origin(p,g,Y=42,rtol=2e-12):
    s2=g-0.25
    tm=math.asinh(Y/p)
    L=boundary_log_v(p,g,Y)
    theta0=math.atan2(1.,L)
    def rhs(t,a):
        v=a[0]
        sh=1/math.cosh(t)
        q=s2+0.75*sh*sh-p*p/(sh*sh)
        return [math.cos(v)**2+q*math.sin(v)**2]
    sol=solve_ivp(rhs,(tm,0),[theta0],method='DOP853',rtol=rtol,atol=rtol*1e-2,max_step=0.08)
    if not sol.success: raise RuntimeError(sol.message)
    return sol.y[0,-1]

def phase_residual(p,g,parity,Y=42,rtol=2e-12):
    phase=phase_origin(p,g,Y,rtol)
    return math.cos(phase) if parity=='even' else math.sin(phase)

def root(g,parity,n,Y=42,rtol=2e-12):
    p0=leading(g,parity,n)
    width=0.005
    for _ in range(15):
        lo=p0*(1-width)
        hi=p0*(1+width)
        if lo<=0:lo=p0*0.5
        fl=phase_residual(lo,g,parity,Y,rtol)
        fh=phase_residual(hi,g,parity,Y,rtol)
        if fl*fh<0:break
        width*=1.75
    else: raise ValueError(f'cannot bracket g={g},parity={parity},n={n},p0={p0}')
    r=brentq(lambda p:phase_residual(p,g,parity,Y,rtol),lo,hi,xtol=1e-17,rtol=1e-14)
    return p0,r,phase_origin(r,g,Y,rtol)

if __name__=='__main__':
    gs=[1.,1.5,2.5,5.]
    rows=[]
    for g in gs:
        for parity in ['even','odd']:
            ns=([1,2,3] if g<=1.5 else [2,3,4,5])
            for n in ns:
                p0,p,angle=root(g,parity,n,Y=42)
                p0b,pb,angleb=root(g,parity,n,Y=24)
                p0c,pc,anglec=root(g,parity,n,Y=64)
                A=g/(4*(g-0.25)*(g+0.75))
                Bproxy=(math.log(p/p0)-A*p0*p0*math.log(p0))/(p0*p0)
                rows.append(dict(g=g,parity=parity,n=n,p0=p0,p_phase=p,p_Y24=pb,p_Y64=pc,phase0=angle,A=A,Bproxy=Bproxy,cutoff_rel=(pc-pb)/p))
                print(f'g={g} {parity} n={n}: p={p:.13g} angle={angle:.5g} Bproxy={Bproxy:.9f} cutoff={((pc-pb)/p):.1e}',flush=True)
    path=Path(__file__).with_name('phase_eigenvalues.csv')
    with path.open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    print('Saved',path)
