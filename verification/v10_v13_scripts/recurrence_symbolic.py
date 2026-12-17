#!/usr/bin/env python3
"""Symbolic verification for V11: local two-scale recursion through degree 3,
degree-4 resonance (x^2 y^2), exact D_tau / log(p) factorization, direct ODE
substitution, and Wronskian finite-part identities.
"""
import sympy as sp
from math import factorial


def coeff_xy(expr, j, k, x, y):
    """Extract the exact coefficient of x^j y^k in an expanded bivariate
    polynomial expr via Taylor differentiation (equivalent to Poly.terms()
    lookup, but avoids sp.Poly domain canonicalization, which is extremely
    slow on rational functions of s with complex coefficients)."""
    co = expr
    if j > 0:
        co = sp.diff(co, x, j)
    if k > 0:
        co = sp.diff(co, y, k)
    return co.subs({x: 0, y: 0}) / (factorial(j) * factorial(k))


def main():
    s = sp.symbols("s", real=True, positive=True)
    g = s**2 + sp.Rational(1, 4)
    I = sp.I
    t, p, D = sp.symbols("t p D")
    x, y = sp.symbols("x y")

    for tau in (-1, 1):
        q = tau * I * s
        a = g / (4 * (1 - q))
        b = 1 / (4 * (1 + q))
        d = g * (a - 1) / (8 * (2 - q))
        e = b / (8 * (2 + q))
        c = (a + g * b) / (2 * q)

        # Degree 3 coefficients
        f30 = g * (d - a + 1) / (12 * (3 - q))
        f03 = e / (12 * (3 + q))
        alpha21 = g * c / (4 * (1 - q))
        beta21 = (d - g * b + 2 * (2 - q) * alpha21) / (4 * (1 - q))
        alpha12 = c / (4 * (1 + q))
        beta12 = (g * e - 2 * (2 + q) * alpha12) / (4 * (1 + q))

        # Check exact factorization identities
        assert sp.simplify(alpha21 - a * c) == 0
        assert sp.simplify(alpha12 - b * c) == 0

        # Degree 4 resonance (x^2 y^2)
        C22_2 = (g * alpha12 + alpha21) / (4 * q)
        assert sp.simplify(C22_2 - sp.Rational(1, 2) * c**2) == 0
        C22_1_loc = (g * beta12 + beta21 - g * e - 2 * C22_2) / (2 * q)

        # Direct substitution into L_tau(F) - (g x - g x^2 + g x^3 - g x^4 + y) F = 0
        def D_op(expr):
            return -2 * x * sp.diff(expr, x) + 2 * y * sp.diff(expr, y) + sp.diff(expr, t)

        def L_op(expr):
            d1 = D_op(expr)
            return D_op(d1) + 2 * q * d1

        F = (
            1
            + a * x
            + b * y
            + d * x**2
            + e * y**2
            + (c * t + D) * x * y
            + f30 * x**3
            + f03 * y**3
            + (alpha21 * t + beta21 + a * D) * x**2 * y
            + (alpha12 * t + beta12 + b * D) * x * y**2
            + (C22_2 * t**2 + (C22_1_loc + c * D) * t) * x**2 * y**2
        )

        rhs_mult = g * x - g * x**2 + g * x**3 - g * x**4 + y
        res = sp.expand(L_op(F) - rhs_mult * F)

        # Verify ALL monomials of total degree <= 3 AND the resonant (2,2) monomial vanish identically
        for j in range(4):
            for k in range(4 - j):
                coeff = coeff_xy(res, j, k, x, y)
                simplified = sp.cancel(sp.together(coeff))
                assert simplified == 0, f"Nonzero residual at tau={tau}, x^{j} y^{k}: {simplified}"
        coeff = coeff_xy(res, 2, 2, x, y)
        simplified = sp.cancel(sp.together(coeff))
        assert simplified == 0, f"Nonzero residual at tau={tau}, x^2 y^2: {simplified}"

        # Check outer log(z) = t + log(p) factorization at degree 3
        L = sp.symbols("L")  # L = log(p)
        P3_t = (
            1 + a * x + b * y + d * x**2 + e * y**2 + c * x * y * t
            + f30 * x**3 + f03 * y**3
            + (alpha21 * t + beta21) * x**2 * y
            + (alpha12 * t + beta12) * x * y**2
        )
        outer_deg3 = (
            P3_t.subs(t, t + L)
            + D * x * y * (1 + a * x + b * y)
        )
        factored = (1 + (D + c * L) * x * y) * P3_t
        res_diff = sp.expand(outer_deg3 - factored)
        for j in range(4):
            for k in range(4 - j):
                coeff = coeff_xy(res_diff, j, k, x, y)
                assert sp.cancel(sp.together(coeff)) == 0, f"Factorization failed at x^{j} y^{k}"

        print(f"tau={tau:+d}: degrees 1-3, (2,2) resonance, and outer factorization PASS")

    # Verify Wronskian finite-part identities
    am = g / (4 * (1 + I * s))
    ap = g / (4 * (1 - I * s))
    bm = 1 / (4 * (1 - I * s))
    bp = 1 / (4 * (1 + I * s))
    cm = I * g / (4 * s * (1 + s**2))
    cp = -cm

    assert sp.simplify(cm + cp) == 0
    assert sp.simplify((cm + 4 * am * bm) - (2 * am / (-2 * I * s))) == 0
    assert sp.simplify(2 * I * s * (cp - cm) - 2 * (am + ap)) == 0
    KI = sp.simplify((4 + 2 * I * s) * am * bp + (4 - 2 * I * s) * ap * bm)
    KO = sp.simplify((-4 + 2 * I * s) * bm * ap + (-4 - 2 * I * s) * bp * am)
    assert sp.simplify(KI - g / (2 * (1 + s**2)**2)) == 0
    assert sp.simplify(KO + KI) == 0
    print("Wronskian identities (including oscillatory u^{-2is} and log u terms): PASS")


if __name__ == "__main__":
    main()
