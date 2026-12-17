#!/usr/bin/env python3
"""Compute B_sigma(g) from a convergent zero-energy hypergeometric quadrature.

No finite-energy eigenvalues or fitted spectral data are used.
All quantities are dimensionless; g>1/4; sigma=0 (even), 1 (odd).
"""
import argparse
import csv
from pathlib import Path
import time
import mpmath as mp

ROOT = Path(__file__).resolve().parent


def coefficients(g_value, sigma, tmax=16, dps=40):
    mp.mp.dps = dps
    g = mp.mpf(str(g_value))
    if g <= mp.mpf('0.25'):
        raise ValueError('Fixed supercritical coupling g>1/4 required')
    s = mp.sqrt(g - mp.mpf('0.25'))
    sigma = int(sigma)
    if sigma not in (0, 1):
        raise ValueError('sigma must be 0 (even) or 1 (odd)')

    # The exact origin-normalized zero-energy hypergeometric solution:
    h = (sigma - mp.mpf('0.5') + 1j*s) / 2
    H = mp.conj(h)
    c = sigma + mp.mpf('0.5')
    A = mp.gamma(c) * mp.gamma(-1j*s) / (
        mp.gamma((sigma-mp.mpf('0.5')-1j*s)/2) *
        mp.gamma((sigma+mp.mpf('1.5')-1j*s)/2))
    a_minus = g / (4*(1+1j*s))
    a_plus = mp.conj(a_minus)
    norm = abs(A)**2

    def phi(u):
        return mp.re(mp.power(u, sigma) * mp.hyp2f1(h, H, c, -u*u))

    def asymptotic_sq(u):
        oscillatory = 2*mp.re(A*A*mp.power(u, 1-2j*s)*(1+2*a_minus/u**2))
        nonoscillatory = 2*norm*(u+(a_minus+a_plus)/u)
        return oscillatory + nonoscillatory

    # P'(u)=asymptotic_sq(u), so the limit of int_0^U phi^2-P(U)
    # equals the following absolutely convergent expression:
    P_at_one = 2*mp.re(A*A*(1/(2-2j*s) + 2*a_minus/(-2j*s))) + norm
    inner_0_1 = mp.quad(lambda u:phi(u)**2, [0, mp.mpf('.25'), mp.mpf('.6'), 1])
    def log_integrand(t):
        u=mp.exp(t)
        return u*(phi(u)**2-asymptotic_sq(u))
    inner_1_inf = mp.fsum(mp.quad(log_integrand, [k,k+1]) for k in range(tmax))
    F = mp.re(inner_0_1 + inner_1_inf-P_at_one)

    # Finite part of the Mellin integral of z^(-3) K_{is}(z)^2.
    # This is exact via its gamma-function meromorphic continuation.
    outer = g/(1+s*s)*(mp.log(2)-mp.mpf('.5')+mp.re(mp.digamma(-1+1j*s)))
    Kout_minus_Kin = -g/(1+s*s)**2
    B = -(F/norm + outer + Kout_minus_Kin)/(4*s*s)
    leading_A = g/(4*s*s*(1+s*s))
    return dict(g=g, sigma=sigma, s=s, A_log=leading_A, B=B,
                F=F, F_normalized=F/norm, outer=outer,
                Kdiff=Kout_minus_Kin, tmax=tmax, dps=dps)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--dps',type=int,default=40)
    parser.add_argument('--tmax',type=int,default=16)
    parser.add_argument('--g',nargs='*',default=['1','2','3','4'])
    args=parser.parse_args()
    result=[]
    started=time.monotonic()
    for g in args.g:
        for sigma in (0,1):
            r=coefficients(g,sigma,args.tmax,args.dps)
            result.append(r)
            print(f'g={g} sigma={sigma} A={mp.nstr(r["A_log"],16)} B={mp.nstr(r["B"],22)} F/|A0|²={mp.nstr(r["F_normalized"],16)}',flush=True)
    csvpath=ROOT/'analytic_B_values.csv'
    with open(csvpath,'w',newline='') as file:
        wr=csv.DictWriter(file,fieldnames=list(result[0])); wr.writeheader()
        wr.writerows([{k:str(v) for k,v in r.items()} for r in result])
    print('elapsed seconds:',round(time.monotonic()-started,2),'saved',csvpath)

if __name__=='__main__': main()
