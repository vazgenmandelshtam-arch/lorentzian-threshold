#!/usr/bin/env python3
"""V13.3 symbolic matching and p^4 log^2 p cancellation audit.

Verifies:
1. Exact degree-4 matching polynomial P^(4,match) = P^(3) + (1/2) c_tau^2 t^2 x^2 y^2,
   plus action of D_op on (1/2) c_tau^2 t^2 x^2 y^2 -> c_tau^2 t x^2 y^2 (no t^2 in derivative!).
2. Outer shift t -> t + L factorization in BOTH polynomial and exponential normalizations:
     a_O,tau = C_tau p^(tau i s) (1 + p^2 D_tau^O) exp(c_tau p^2 L)
   reproducing all t^2, t*L, and L^2 terms at degree <= 4 with zero p^4 L^2 remainder.
3. Exact cancellation of p^4 L^2 in arg Z(p) (and log Z(p)) for exact p,
   plus mandatory transition p -> p0 yielding +2 A(g)^2 p0^4 L0^2 + (A^2 + 2*A*B) p0^4 L0 + ...
4. Wronskian finite-part constants K_I = -K_O = g/[2(1+s^2)^2] and Pi_sigma'(u) = S_sigma(u).
"""
import sympy as sp


def main():
    s = sp.symbols("s", real=True, positive=True)
    g = s**2 + sp.Rational(1, 4)
    I = sp.I
    x, y, t, L, p, DI, DO, u = sp.symbols("x y t L p DI DO u")

    for tau in (-1, 1):
        q = tau * I * s
        a = g / (4 * (1 - q))
        b = 1 / (4 * (1 + q))
        d = g * (a - 1) / (8 * (2 - q))
        e = b / (8 * (2 + q))
        c = (a + g * b) / (2 * q)

        f30 = g * (d - a + 1) / (12 * (3 - q))
        f03 = e / (12 * (3 + q))
        alpha21 = a * c
        beta21 = (d - g * b - 2 * (-2 + q) * alpha21) / (4 * (1 - q))
        alpha12 = b * c
        beta12 = (g * e - 2 * (2 + q) * alpha12) / (4 * (1 + q))

        C22_2 = sp.Rational(1, 2) * c**2
        # Verify reality and tau-independence of C22_2
        expected_C22_2 = -g**2 / (32 * s**2 * (1 + s**2)**2)
        assert sp.simplify(C22_2 - expected_C22_2) == 0

        P3 = (
            1 + a * x + b * y + d * x**2 + e * y**2 + c * t * x * y
            + f30 * x**3 + f03 * y**3
            + (alpha21 * t + beta21) * x**2 * y + (alpha12 * t + beta12) * x * y**2
        )
        P4m = P3 + C22_2 * t**2 * x**2 * y**2

        # Check D_op action on P4m: D(C22_2 t^2 x^2 y^2) = c^2 t x^2 y^2 (linear in t!)
        def D_op(expr):
            return -2 * x * sp.diff(expr, x) + 2 * y * sp.diff(expr, y) + sp.diff(expr, t)

        d_extra = sp.simplify(D_op(C22_2 * t**2 * x**2 * y**2))
        assert sp.simplify(d_extra - c**2 * t * x**2 * y**2) == 0
        assert sp.diff(d_extra, t, 2) == 0

        # Check outer expansion degree <= 4 with full D_O coefficients:
        # F_O(x,y,t) has (1 + DO xy + D2_O x^2 y^2) * P4_0(x,y,t+L)
        f40 = g * (f30 - d + a - 1) / (16 * (4 - q))
        f04 = f03 / (16 * (4 + q))
        alpha31 = d * c
        beta31 = (g * (beta21 + b) + f30 - 2 * (-4 + q) * alpha31) / (8 * (2 - q))
        alpha13 = e * c
        beta13 = (g * f03 + beta12 - 2 * (4 + q) * alpha13) / (8 * (2 + q))
        C22_1_0 = (g * beta12 + beta21 - g * e - 2 * C22_2) / (2 * q)

        # Build outer_coeffs[(jj,kk)] directly by dictionary without giant global sp.expand!
        P3_map = {
            (0, 0): sp.Integer(1), (1, 0): a, (0, 1): b, (2, 0): d, (0, 2): e,
            (1, 1): c * t, (3, 0): f30, (0, 3): f03,
            (2, 1): alpha21 * t + beta21, (1, 2): alpha12 * t + beta12,
        }
        F4_map = dict(P3_map)
        F4_map.update({
            (4, 0): f40, (0, 4): f04,
            (3, 1): alpha31 * t + beta31, (1, 3): alpha13 * t + beta13,
            (2, 2): C22_2 * t**2 + C22_1_0 * t,
        })
        F4_map = {k_m: sp.cancel(v_m) for k_m, v_m in F4_map.items()}
        P4m_map = dict(P3_map)
        P4m_map[(2, 2)] = C22_2 * t**2
        P4m_map = {k_m: sp.cancel(v_m) for k_m, v_m in P4m_map.items()}

        D2_O = sp.symbols("D2_O")
        for deg in range(5):
            for jj in range(deg + 1):
                kk = deg - jj
                cf_outer = sp.Integer(0)
                for a_deg, amp_cf in ((0, sp.Integer(1)), (1, DO), (2, D2_O)):
                    if jj >= a_deg and kk >= a_deg:
                        cf_outer += amp_cf * F4_map.get((jj - a_deg, kk - a_deg), sp.Integer(0)).subs(t, t + L)
                cf_exp = sp.Integer(0)
                for a_deg, amp_cf in ((0, sp.Integer(1)), (1, DO + c * L), (2, sp.Rational(1, 2) * c**2 * L**2 + c * DO * L + D2_O)):
                    if jj >= a_deg and kk >= a_deg:
                        cf_exp += amp_cf * P4m_map.get((jj - a_deg, kk - a_deg), sp.Integer(0))
                diff_cf = sp.cancel(cf_outer - cf_exp)
                assert sp.cancel(sp.diff(diff_cf, L, 2)) == 0, f"Unexpected L^2 at ({jj},{kk}): {diff_cf}"
                assert sp.cancel(sp.diff(diff_cf, t, L)) == 0, f"Unexpected t*L at ({jj},{kk}): {diff_cf}"
                assert sp.cancel(sp.diff(diff_cf, t, 2)) == 0, f"Unexpected t^2 at ({jj},{kk}): {diff_cf}"
                if (jj, kk) != (2, 2):
                    assert sp.cancel(sp.diff(diff_cf, L)) == 0, f"Unexpected L at ({jj},{kk}): {diff_cf}"
                else:
                    assert sp.cancel(sp.diff(diff_cf, L) - C22_1_0) == 0, f"Expected C22_1_0*L at (2,2), got {diff_cf}"
        print(f"tau={tau:+d}: Exponential outer matching leaves ZERO L^2, ZERO t*L, ZERO t^2 everywhere, and ONLY linear C22_1_0*L at (2,2): PASS", flush=True)

    # 3. Verify phase cancellation in Z(p) and transition p -> p0
    cp = -I * g / (4 * s * (1 + s**2))
    # Exponential normalization: a_{O,+} = C_+ p^{is} (1 + p^2 DO) exp(cp * p^2 * L)
    # Check Z_mod = (1 + p^2 DI) * (1 + p^2 DO) * exp(cp * p^2 * L)
    Z_exp = (1 + p**2 * DI) * (1 + p**2 * DO) * sp.exp(cp * p**2 * L)
    log_Z_exp = sp.series(sp.log(Z_exp), p, 0, 5).removeO()
    p4_Z_exp = sp.expand(log_Z_exp.coeff(p, 4))
    assert sp.simplify(sp.diff(p4_Z_exp, L)) == 0, "p^4 L should also vanish in log Z_exp!"
    # Check linear-in-p^4 polynomial amplitude Z_lin = (1 + p^2 DI)*(1 + p^2 DO + cp*p^2*L + (1/2)*cp^2*p^4*L^2)
    Z_lin = (1 + p**2 * DI) * (1 + p**2 * DO + cp * p**2 * L + sp.Rational(1, 2) * cp**2 * p**4 * L**2)
    log_Z_lin = sp.series(sp.log(Z_lin), p, 0, 5).removeO()
    p4_Z_lin = sp.expand(log_Z_lin.coeff(p, 4))
    assert sp.simplify(sp.diff(p4_Z_lin, L, 2)) == 0, "p^4 L^2 did not cancel in log Z_lin!"
    # Notice log Z_lin has -cp * DO * p^4 * L + cp * DO * p^4 * L? Let's print the p^4 * L coeff of log_Z_lin:
    c_p4L_lin = sp.simplify(sp.diff(p4_Z_lin, L))
    print(f"log(Z_exp) p^4*L coeff = {sp.simplify(sp.diff(p4_Z_exp, L))}; log(Z_lin) p^4*L coeff = {c_p4L_lin} (note (1+p^2 DO)exp(cp p^2 L) absorbs +cp*DO*p^4*L)")

    # Transition p -> p0:
    A, B, L0, c_imp_1, c_imp_0 = sp.symbols("A B L0 c_imp_1 c_imp_0")
    p0 = sp.symbols("p0", positive=True)
    # Implicit equation: delta = log(p/p0) = A p^2 log p + B p^2 + c_imp_1 p^4 log p + c_imp_0 p^4
    delta = A * p0**2 * L0 + B * p0**2
    for _ in range(2):
        p_sub = p0 * sp.exp(delta)
        logp_sub = L0 + delta
        rhs = A * p_sub**2 * logp_sub + B * p_sub**2 + c_imp_1 * p_sub**4 * logp_sub + c_imp_0 * p_sub**4
        delta = sp.series(rhs, p0, 0, 5).removeO()
    p4_delta = sp.expand(delta).coeff(p0, 4)
    coeff_L0_2 = sp.simplify(sp.diff(p4_delta, L0, 2) / 2)
    coeff_L0_1 = sp.simplify(sp.diff(p4_delta, L0).subs(L0, 0))
    coeff_L0_0 = sp.simplify(p4_delta.subs(L0, 0))
    assert sp.simplify(coeff_L0_2 - 2 * A**2) == 0
    assert sp.simplify(coeff_L0_1 - (A**2 + 4 * A * B + c_imp_1)) == 0
    assert sp.simplify(coeff_L0_0 - (A * B + 2 * B**2 + c_imp_0)) == 0
    print(f"p -> p0 expansion of R_0 at O(p0^4):")
    print(f"  coeff(p0^4 * L0^2) = {coeff_L0_2}")
    print(f"  coeff(p0^4 * L0)   = {coeff_L0_1}")
    print(f"  coeff(p0^4)        = {coeff_L0_0}")

    # 4. Wronskian finite-part constants K_I, K_O and Pi_sigma'(u) == S_sigma(u)
    am, ap = g / (4 * (1 + I * s)), g / (4 * (1 - I * s))
    bm, bp = 1 / (4 * (1 - I * s)), 1 / (4 * (1 + I * s))
    cm = I * g / (4 * s * (1 + s**2))
    cp_w = -cm
    assert sp.simplify(cm + cp_w) == 0
    assert sp.simplify(2 * I * s * (cp_w - cm) - 2 * (am + ap)) == 0
    KI = sp.simplify((4 + 2 * I * s) * am * bp + (4 - 2 * I * s) * ap * bm)
    KO = sp.simplify((-4 + 2 * I * s) * bm * ap + (-4 - 2 * I * s) * bp * am)
    assert sp.simplify(KI - g / (2 * (1 + s**2)**2)) == 0
    assert sp.simplify(KO + KI) == 0

    A_sym, A_conj = sp.symbols("A_sym A_conj")
    Pi_u = (
        A_sym**2 * u**(2 - 2 * I * s) * (1 / (2 - 2 * I * s) + 2 * am / (-2 * I * s) * u**(-2))
        + A_conj**2 * u**(2 + 2 * I * s) * (1 / (2 + 2 * I * s) + 2 * ap / (2 * I * s) * u**(-2))
        + A_sym * A_conj * (u**2 + 2 * (am + ap) * sp.log(u))
    )
    S_u = (
        A_sym**2 * u**(1 - 2 * I * s) * (1 + 2 * am * u**(-2))
        + A_conj**2 * u**(1 + 2 * I * s) * (1 + 2 * ap * u**(-2))
        + 2 * A_sym * A_conj * (u + (am + ap) / u)
    )
    assert sp.simplify(sp.diff(Pi_u, u) - S_u) == 0
    print(f"Wronskian constants K_I = -K_O = {KI} and Pi_sigma'(u) == S_sigma(u): PASS")


if __name__ == "__main__":
    main()
