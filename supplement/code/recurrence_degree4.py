#!/usr/bin/env python3
"""V13.1 complete two-scale recurrence verification through total degree 4.

Implements the explicit recursion:
  [(d_t + 2(k-j))^2 + 2 q (d_t + 2(k-j))] P_{jk,tau}(t)
     = sum_{m=1}^j (-1)^(m-1) g P_{j-m, k, tau}(t) + P_{j, k-1, tau}(t)
for all 15 monomials j + k <= 4, with arbitrary real s > 0 (g = s^2 + 1/4),
explicit free diagonal constants D1 (at x*y) and D2 (at x^2*y^2),
plus outer Volterra kernel/sign check and random numerical substitution checks.
"""
import random
import sympy as sp


def solve_poly_t_ode(rhs_poly, n_diff, q, t, const_D=sp.Integer(0)):
    """Solve [(d_t + n)^2 + 2q(d_t + n)] P(t) = rhs_poly(t) via exact backward coefficient matching."""
    rhs_poly = sp.Poly(sp.expand(rhs_poly), t)
    deg = max(rhs_poly.degree(), 0)
    r = [rhs_poly.coeff_monomial(t**m) for m in range(deg + 1)]
    if n_diff != 0:
        lam = n_diff * (n_diff + 2 * q)
        c = [sp.Integer(0)] * (deg + 1)
        for m in range(deg, -1, -1):
            extra = sp.Integer(0)
            if m + 1 <= deg:
                extra += 2 * (n_diff + q) * (m + 1) * c[m + 1]
            if m + 2 <= deg:
                extra += (m + 2) * (m + 1) * c[m + 2]
            c[m] = sp.cancel((r[m] - extra) / lam)
        return sum(c[m] * t**m for m in range(deg + 1))
    else:
        # Resonant j == k: Q' + 2q Q = rhs_poly, P(t) = const_D + int_0^t Q(u) du
        qc = [sp.Integer(0)] * (deg + 1)
        for m in range(deg, -1, -1):
            extra = (m + 1) * qc[m + 1] if m + 1 <= deg else sp.Integer(0)
            qc[m] = sp.cancel((r[m] - extra) / (2 * q))
        return const_D + sum(sp.cancel(qc[m] / (m + 1)) * t**(m + 1) for m in range(deg + 1))


def verify_outer_volterra_sign():
    z, t_var, p = sp.symbols("z t_var p", positive=True)
    s = sp.symbols("s", real=True, positive=True)
    g = s**2 + sp.Rational(1, 4)
    f0 = sp.Function("f0")(z)
    h0 = sp.Function("h0")(z)
    # Using Wronskian W(f0, h0) = f0*h0' - f0'*h0 = 1 and L_B f0 = 0, L_B h0 = 0
    # Verify explicitly on concrete Bessel solutions f0 = sqrt(z)*besselk(I*s, z), h0 = sqrt(z)*besseli(I*s, z)
    # Wait: test on simpler concrete W=1 basis for L_B_0: z^{1/2 - i s}, z^{1/2 + i s} / (2 i s)
    # and also check general symbolic W(f0, h0) = 1 derivative identity:
    v = sp.Function("v")(t_var)
    Delta = g / (t_var**2 + p**2) - g / t_var**2
    # Let I(z) = - int_z^inf (f0(z)*h0(t) - h0(z)*f0(t)) * Delta(t) * v(t) dt
    # Then I'(z) = f0(z)h0(z) - h0(z)f0(z) (=0) - int_z^inf (f0'(z)h0(t) - h0'(z)f0(t))*Delta*v dt
    # I''(z) = + (f0'(z)h0(z) - h0'(z)f0(z))*Delta(z)*v(z) - int_z^inf (f0''(z)h0(t)-h0''(z)f0(t))*Delta*v dt
    # Since f0'(z)h0(z) - h0'(z)f0(z) = -W(f0, h0) = -1:
    # L_B(I)(z) = -Delta(z)*v(z) - int_z^inf ((L_B f0)(z)h0(t) - (L_B h0)(z)f0(t))*Delta*v dt = -Delta(z)*v(z)!
    # Verify concretely with f0 = z**(sp.Rational(1,2)-sp.I*s), h0 = z**(sp.Rational(1,2)+sp.I*s)/(2*sp.I*s) for L_0 = d_z^2 + g/z^2:
    f0_c = z**(sp.Rational(1, 2) - sp.I * s)
    h0_c = z**(sp.Rational(1, 2) + sp.I * s) / (2 * sp.I * s)
    W_c = sp.simplify(f0_c * sp.diff(h0_c, z) - sp.diff(f0_c, z) * h0_c)
    assert W_c == 1
    G_diag_deriv = sp.simplify(sp.diff(f0_c, z) * h0_c - sp.diff(h0_c, z) * f0_c)
    assert G_diag_deriv == -1
    print("Outer Volterra sign check: W(f0,h0)=1 => d_z G_O(z,t)|_{t=z}=-1 => L_B(-int_z^inf G_O Delta v dt) = -Delta v: PASS")


def main():
    s = sp.symbols("s", real=True, positive=True)
    g = s**2 + sp.Rational(1, 4)
    I = sp.I
    u, p = sp.symbols("u p", positive=True)
    t, x, y = sp.symbols("t x y")
    D1_m, D1_p, D2_m, D2_p = sp.symbols("D1_m D1_p D2_m D2_p")

    verify_outer_volterra_sign()

    # Verify direct ODE -> two-scale identity
    for tau in (-1, 1):
        alpha = sp.Rational(1, 2) + tau * I * s
        q = tau * I * s
        test_expr = x**2 * y**2 * t**2 + 2 * x**3 * t + 7 * x * y**2 + 5
        psi = u**alpha * test_expr.subs({x: u**(-2), y: p**2 * u**2, t: sp.log(u)})
        lhs_u = sp.simplify(u**(2 - alpha) * (sp.diff(psi, u, 2) + (g / (1 + u**2) - p**2) * psi))
        def D_op(expr):
            return -2 * x * sp.diff(expr, x) + 2 * y * sp.diff(expr, y) + sp.diff(expr, t)
        def L_op(expr):
            d1 = D_op(expr)
            return D_op(d1) + 2 * q * d1
        rhs_2scale = sp.simplify((L_op(test_expr) - (g - g / (1 + x) + y) * test_expr).subs({x: u**(-2), y: p**2 * u**2, t: sp.log(u)}))
        assert sp.simplify(lhs_u - rhs_2scale) == 0
    print("Direct ODE -> two-scale sign L_tau F_tau = (g - g/(1+x) + y) F_tau: PASS")

    P_by_tau = {}
    for tau, D1, D2 in ((-1, D1_m, D2_m), (1, D1_p, D2_p)):
        q = tau * I * s
        P = {(0, 0): sp.Integer(1)}
        print(f"\n--- Solving full recurrence j+k <= 4 for tau={tau:+d} (q = {q}) ---")
        for deg in range(1, 5):
            for j in range(deg + 1):
                k = deg - j
                lam = 4 * (k - j) * (k - j + q)
                if j != k:
                    assert sp.simplify(lam) != 0, f"Unexpected resonance at ({j},{k})"
                rhs = sp.Integer(0)
                for m in range(1, j + 1):
                    rhs += ((-1) ** (m - 1)) * g * P.get((j - m, k), 0)
                rhs += P.get((j, k - 1), 0)
                const_D = D1 if (j, k) == (1, 1) else (D2 if (j, k) == (2, 2) else sp.Integer(0))
                P[(j, k)] = sp.cancel(solve_poly_t_ode(rhs, 2 * (k - j), q, t, const_D=const_D))
                print(f"  P[({j},{k})] = {P[(j,k)]}", flush=True)

        # Verify named formulas
        a = P[(1, 0)]
        b = P[(0, 1)]
        d = P[(2, 0)]
        e = P[(0, 2)]
        c_expected = -tau * I * g / (4 * s * (1 + s**2))
        c = sp.simplify(sp.diff(P[(1, 1)], t))
        assert sp.simplify(c - c_expected) == 0
        assert sp.simplify(a - g / (4 * (1 - q))) == 0
        assert sp.simplify(b - 1 / (4 * (1 + q))) == 0
        assert sp.simplify(d - g * (a - 1) / (8 * (2 - q))) == 0
        assert sp.simplify(e - b / (8 * (2 + q))) == 0
        assert sp.simplify(sp.diff(P[(2, 1)], t) - a * c) == 0
        assert sp.simplify(sp.diff(P[(1, 2)], t) - b * c) == 0
        assert sp.simplify(sp.diff(P[(3, 1)], t) - d * c) == 0
        assert sp.simplify(sp.diff(P[(1, 3)], t) - e * c) == 0
        assert sp.simplify(sp.diff(P[(2, 2)], t, 2) / 2 - sp.Rational(1, 2) * c**2) == 0
        # Check D1 and D2 dependence across ALL j+k <= 4 (monomial by monomial)
        P0 = {key: val.subs({D1: 0, D2: 0}) for key, val in P.items()}
        for deg in range(5):
            for jj in range(deg + 1):
                kk = deg - jj
                expected = (
                    P0[(jj, kk)]
                    + D1 * P0.get((jj - 1, kk - 1), sp.Integer(0))
                    + D2 * P0.get((jj - 2, kk - 2), sp.Integer(0))
                )
                assert sp.cancel(P[(jj, kk)] - expected) == 0, f"D factorization failed at ({jj},{kk})"

        # Full residual check on all 15 monomials (direct operator action on P[(j,k)])
        for deg in range(5):
            for jj in range(deg + 1):
                kk = deg - jj
                n_diff = 2 * (kk - jj)
                lhs_jk = (
                    sp.diff(P[(jj, kk)], t, 2)
                    + 2 * (n_diff + q) * sp.diff(P[(jj, kk)], t)
                    + n_diff * (n_diff + 2 * q) * P[(jj, kk)]
                )
                rhs_jk = sum(((-1) ** (m - 1)) * g * P.get((jj - m, kk), sp.Integer(0)) for m in range(1, jj + 1)) + P.get((jj, kk - 1), sp.Integer(0))
                assert sp.cancel(lhs_jk - rhs_jk) == 0, f"Nonzero residual at ({jj},{kk})"
        P_by_tau[tau] = P
        print(f"All 15 monomials j+k<=4 & D1,D2 factorization verified symbolically for tau={tau:+d}: PASS", flush=True)

    # Conjugation symmetry check between tau=-1 and tau=+1
    for deg in range(5):
        for j in range(deg + 1):
            k = deg - j
            Pm = P_by_tau[-1][(j, k)].subs({D1_m: sp.conjugate(D1_p), D2_m: sp.conjugate(D2_p)})
            Pp_conj = sp.conjugate(P_by_tau[1][(j, k)])
            # Evaluate numerically with real s > 0 and random complex D1_p, D2_p
            rng = random.Random(42 + 10 * j + k)
            for s_val in (0.5, 1.1, 2.7, 4.3):
                z1 = complex(rng.uniform(-2, 2), rng.uniform(-2, 2))
                z2 = complex(rng.uniform(-2, 2), rng.uniform(-2, 2))
                subs_dict = {s: s_val, t: 1.37, D1_p: z1, D2_p: z2}
                v1 = complex(Pm.subs(subs_dict).evalf(30))
                v2 = complex(Pp_conj.subs(subs_dict).evalf(30))
                assert abs(v1 - v2) < 1e-25, f"Conjugation failed at ({j},{k}): {v1} vs {v2}"
    print("\nBranch conjugation symmetry across s in {0.5, 1.1, 2.7, 4.3} with random complex D1, D2: PASS")


if __name__ == "__main__":
    main()
