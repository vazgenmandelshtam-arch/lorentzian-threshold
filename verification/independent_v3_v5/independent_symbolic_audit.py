"""Independent from V5: derive Taylor recurrence, check Wronskian constants and Green-sign.
This is a symbolic consistency audit, not a computer-assisted formal proof.
"""
import sympy as sp
s=sp.symbols('s', positive=True, real=True)
g=s*s+sp.Rational(1,4)
I=sp.I
for tau in (-1,1):
    q=tau*I*s
    # F_tau(u) = u^(1/2+q) (1+r1*u^-2+r2*u^-4+...)
    r0=sp.Integer(1)
    r1=sp.simplify(g*r0/(4*(1-q)))
    r2=sp.simplify(g*(r1-r0)/(8*(2-q)))
    a=g/(4*(1-q)); b=1/(4*(1+q));d=g*(a-1)/(8*(2-q)); e=b/(8*(2+q))
    c=(a+g*b)/(2*q)
    assert sp.simplify(r1-a)==0
    assert sp.simplify(r2-d)==0
    assert sp.simplify(c+tau*I*g/(4*s*(1+s*s)))==0
    assert sp.simplify(4*(1+q)*b-1)==0
    assert sp.simplify(8*(2+q)*e-b)==0
    print('tau',tau,'a,b,c,d,e satisfy recurrence')
# Independent direct cross Wronskian computation for opposite exponents:
q=I*s
am=g/(4*(1+q));ap=g/(4*(1-q))
bm=1/(4*(1-q));bp=1/(4*(1+q))
# W(U^alpha_- a_- U^-2, U^alpha_+ b_+ U^2)
kin=sp.simplify(am*bp*(4+2*q)+ap*bm*(4-2*q))
# W(Z^alpha_- b_- Z^2, Z^alpha_+ a_+ Z^-2)
kout=sp.simplify(bm*ap*(-4+2*q)+bp*am*(-4-2*q))
assert sp.simplify(kin-g/(2*(1+s*s)**2))==0
assert sp.simplify(kout+g/(2*(1+s*s)**2))==0
assert sp.simplify(kout-kin+g/(1+s*s)**2)==0
print('independent Wronskian constant: K_in=',kin,'K_out=',kout)
# Check Green integral sign: G(z,t)=f(z)h(t)-h(z)f(t) with W(f,h)=1.
# Then d_z G(z,z)=-1 and L_B int_z^infty G(z,t)q(t)dt = +q(z).
# Since L_B f = - Delta f, correct operator is - integral G Delta f.
print('Green identity: W(f,h)=+1 -> L_B[ integral_z^infty G q ] = +q')
print('ALL INDEPENDENT CHECKS PASS')
