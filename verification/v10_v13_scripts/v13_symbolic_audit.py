#!/usr/bin/env python3
"""V13 full symbolic and high-precision numerical audit script.

Verifies:
1. Exact two-scale local ODE sign: L_tau F_tau = (g - g/(1+x) + y) F_tau.
2. Full degree 0..4 recurrence: uniqueness of (2,2) t^2 resonance, exact residual = 0
   through degree 4, and exact t^2 / t*L / L^2 cancellation in the matching matrix M^(4,match).
3. Exact cancellation of p^4 log^2 p inside arg Z(p*), proving zero p*^4 log^2 p* term
   and exact +2 A(g)^2 (p0)^4 (log p0)^2 coefficient upon passing from p* to p0.
4. Phase identity arg(A_{sigma,-} C_+) == -theta_sigma(s) - s log 2 (mod 2*pi) and
   arg Z(p*) + pi*n = O(p*^4 |log p*|) against eigenvalues.csv.
5. Exact SymPy identity for the near-critical s -> 0+ digamma combination.
"""
import csv
import sympy as sp
import mpmath as mp


def verify_ode_sign_and_degree4():
    s = sp.symbols("s", real=True, positive=True)
    g = s**2 + sp.Rational(1, 4)
    I = sp.I
    u, p = sp.symbols("u p", positive=True)
    t, D, x, y, L = sp.symbols("t D x y L")

    # 1. Verify ODE transformation sign directly in u
    for tau in (-1, 1):
        alpha = sp.Rational(1, 2) + tau * I * s
        q = tau * I * s
        F_sym = sp.Function("F")(u**(-2), p**2 * u**2, sp.log(u))
        psi = u**alpha * F_sym
        ode_lhs = u**2 * (sp.diff(psi, u, 2) + (g / (1 + u**2) - p**2) * psi) / u**alpha
        ode_lhs_sub = sp.simplify(
            ode_lhs.subs({u**(-2): x, p**2 * u**2: y, u**2 * p**2: y, u**(-4): x**2})
        )
        # Compare against L_tau(F) - (g - g/(1+x) + y) F using chain rule directly
        F_fn = sp.Function("F")(x, y, t)
        def D_op(expr):
            return -2 * x * sp.diff(expr, x) + 2 * y * sp.diff(expr, y) + sp.diff(expr, t)
        def L_op(expr):
            d1 = D_op(expr)
            return D_op(d1) + 2 * q * d1
        # Evaluate L_op(F(x,y,t)) with x=u^-2, y=p^2 u^2, t=log u
        L_in_u = L_op(F_fn).subs({x: u**(-2), y: p**2 * u**2, t: sp.log(u)})
        # Actually compare directly by substituting concrete monomial x^j y^k t^m
        test_mono = x**2 * y**3 * t**2 + 3 * x * t + 5 * y**2
        psi_test = u**alpha * test_mono.subs({x: u**(-2), y: p**2 * u**2, t: sp.log(u)})
        sch_u = sp.simplify(
            u**(2 - alpha) * (sp.diff(psi_test, u, 2) + (g / (1 + u**2) - p**2) * psi_test)
        )
        two_scale = sp.simplify(
            (L_op(test_mono) - (g - g / (1 + x) + y) * test_mono).subs(
                {x: u**(-2), y: p**2 * u**2, t: sp.log(u)}
            )
        )
        assert sp.simplify(sch_u - two_scale) == 0, f"ODE sign mismatch for tau={tau}"
    print("1. Local two-scale ODE sign L_tau F_tau = (g - g/(1+x) + y) F_tau: PASS")

    # 2. Full degree 0..4 solution and resonance verification
    for tau in (-1, 1):
        q = tau * I * s
        def lam(j, k):
            return 4 * (k - j) * (k - j + q)

        # Verify no resonance on total degree <= 4 except (j,j)
        for deg in range(1, 5):
            for j in range(deg + 1):
                k = deg - j
                if j != k:
                    assert sp.simplify(lam(j, k)) != 0

        a = g / lam(1, 0)
        b = 1 / lam(0, 1)
        d = g * (a - 1) / lam(2, 0)
        e = b / lam(0, 2)
        c = (a + g * b) / (2 * q)

        f30 = g * (d - a + 1) / lam(3, 0)
        f03 = e / lam(0, 3)
        alpha21 = g * c / lam(2, 1)
        beta21 = (d - g * b + (4 * 1 - 4 * 2 - 2 * q + 4 * (-1) + 4) * alpha21)  # compute cleanly via residual
        # Let's compute beta21, alpha12, beta12 cleanly using exact formula:
        # L((alpha t + beta) x^j y^k) = [lam(j,k)(alpha t + beta) + 2(2(k-j)+q)alpha] x^j y^k
        alpha21 = g * c / lam(2, 1)
        beta21 = (d - g * b - 2 * (-2 + q) * alpha21) / lam(2, 1)
        alpha12 = c / lam(1, 2)
        beta12 = (g * e - 2 * (2 + q) * alpha12) / lam(1, 2)

        assert sp.simplify(alpha21 - a * c) == 0
        assert sp.simplify(alpha12 - b * c) == 0

        # Degree 4 coefficients: (4,0), (3,1), (2,2), (1,3), (0,4)
        # RHS of (g x - g x^2 + g x^3 - g x^4 + y) * F:
        # (4,0): g*(f30 - d + a - 1)
        f40 = g * (f30 - d + a - 1) / lam(4, 0)
        # (0,4): f03
        f04 = f03 / lam(0, 4)
        # (3,1): rhs has (g*(alpha21*t + beta21 + a*D) - g*(c*t + D) + g*b + f30)
        # Wait: x*(alpha21 t + beta21 + a*D) x^2 y - x^2*(c t + D) x y + x^3*(b y) + y*(f30 x^3)
        # So RHS_(3,1) = [g*(alpha21 - c)]*t + [g*(beta21 + a*D - D + b) + f30]
        # Notice g*(alpha21 - c) + ... wait: check coefficient of t in (3,1):
        alpha31 = g * (alpha21 - c) / lam(3, 1)
        beta31 = (g * (beta21 + (a - 1) * D + b) + f30 - 2 * (-4 + q) * alpha31) / lam(3, 1)
        # Check whether alpha31 == d * c!
        assert sp.simplify(alpha31 - d * c) == 0, "Expected alpha31 == d * c!"

        # (1,3): RHS from x*(f03 y^3) + y*(alpha12 t + beta12 + b D) x y^2:
        alpha13 = alpha12 / lam(1, 3)
        beta13 = (g * f03 + beta12 + b * D - 2 * (4 + q) * alpha13) / lam(1, 3)
        assert sp.simplify(alpha13 - e * c) == 0, "Expected alpha13 == e * c!"

        # (2,2): L(C22_2 t^2 + C22_1 t) = 2*C22_2 + 2*q*(2*C22_2 t + C22_1)
        # RHS_(2,2) from: g*x*(alpha12 t + beta12 + b D) - g*x^2*(e) + y*(alpha21 t + beta21 + a D)
        # Note y * x^2 y = x^2 y^2; x * x y^2 = x^2 y^2; -g x^2 * y^2 = -g e x^2 y^2
        # Equating t^1: 4*q*C22_2 = g*alpha12 + alpha21
        C22_2 = (g * alpha12 + alpha21) / (4 * q)
        assert sp.simplify(C22_2 - sp.Rational(1, 2) * c**2) == 0
        # Equating t^0: 2*C22_2 + 2*q*C22_1 = g*(beta12 + b*D) - g*e + beta21 + a*D
        C22_1 = (g * (beta12 + b * D) - g * e + beta21 + a * D - 2 * C22_2) / (2 * q)
        # Check D-part of C22_1 equals c * D!
        assert sp.simplify(sp.diff(C22_1, D) - c) == 0

        def D_op(expr):
            return -2 * x * sp.diff(expr, x) + 2 * y * sp.diff(expr, y) + sp.diff(expr, t)
        def L_op(expr):
            d1 = D_op(expr)
            return D_op(d1) + 2 * q * d1

        F4 = (
            1 + a * x + b * y + d * x**2 + e * y**2 + (c * t + D) * x * y
            + f30 * x**3 + f03 * y**3
            + (alpha21 * t + beta21 + a * D) * x**2 * y
            + (alpha12 * t + beta12 + b * D) * x * y**2
            + f40 * x**4 + f04 * y**4
            + (alpha31 * t + beta31) * x**3 * y
            + (alpha13 * t + beta13) * x * y**3
            + (C22_2 * t**2 + C22_1 * t) * x**2 * y**2
        )
        pot4 = g * x - g * x**2 + g * x**3 - g * x**4 + y
        res = sp.expand(L_op(F4) - pot4 * F4)
        poly = sp.Poly(res, x, y)
        for (j, k), coeff in poly.terms():
            if j + k <= 4:
                assert sp.simplify(coeff) == 0, f"Residual at tau={tau}, ({j},{k}): {coeff}"

        # 3. Verify degree-4 matching polynomial P^{(4,match)} with 1/2 c^2 t^2 x^2 y^2
        P3_t = (
            1 + a * x + b * y + d * x**2 + e * y**2 + c * x * y * t
            + f30 * x**3 + f03 * y**3
            + (alpha21 * t + beta21) * x**2 * y + (alpha12 * t + beta12) * x * y**2
        )
        P4_match = P3_t + C22_2 * t**2 * x**2 * y**2
        # Check t^2 / t*L / L^2 terms in outer shifted polynomial F4.subs(t, t+L)
        outer_shift = F4.subs(t, t + L)
        outer_prefactor = 1 + D * x * y + c * L * x * y + C22_2 * L**2 * x**2 * y**2
        diff_outer = sp.Poly(sp.expand(outer_shift - outer_prefactor * P4_match), x, y)
        # At (2,2), diff_outer must have ZERO t^2, ZERO t*L, ZERO L^2!
        c22 = diff_outer.coeff_monomial(x**2 * y**2)
        assert sp.simplify(sp.diff(c22, t, 2)) == 0
        assert sp.simplify(sp.diff(c22, t, L)) == 0
        assert sp.simplify(sp.diff(c22, L, 2)) == 0
        # Also at (3,1) and (1,3), check no t^2, t*L, L^2 (in fact they are linear in t+L, no L^2 or t^2)
        for mon in (x**3 * y, x * y**3, x**4, y**4):
            cm = diff_outer.coeff_monomial(mon)
            assert sp.simplify(sp.diff(cm, t, 2)) == 0
            assert sp.simplify(sp.diff(cm, L, 2)) == 0
            assert sp.simplify(sp.diff(cm, t, L)) == 0
        print(f"2. Degree 0..4 recurrence & matching polynomial P^(4,match) (tau={tau:+d}): PASS")

    # 4. Exact cancellation of p^4 log^2 p inside arg Z(p*) and +2 A^2 on p0
    DI, DO, p_sym, L_sym = sp.symbols("DI DO p_sym L_sym")
    cp = -I * g / (4 * s * (1 + s**2))
    Z_factor = (1 + p_sym**2 * DI) * (1 + p_sym**2 * DO + cp * p_sym**2 * L_sym + sp.Rational(1, 2) * cp**2 * p_sym**4 * L_sym**2)
    log_series = sp.series(sp.log(Z_factor), p_sym, 0, 5).removeO()
    p4_coeff = sp.expand(log_series.coeff(p_sym, 4))
    assert sp.simplify(sp.diff(p4_coeff, L_sym, 2)) == 0, "p^4 L^2 did not cancel!"
    # Also check (1/2 cp^2) is purely real
    assert sp.simplify(sp.im(sp.Rational(1, 2) * cp**2)) == 0

    # Pass from p* to p0: log(p*/p0) = A p*^2 log p* + B p*^2 + O(p*^4 |log p*|)
    A, B, lp0 = sp.symbols("A B lp0")
    p0_sym = sp.symbols("p0_sym", positive=True)
    # Use iterative substitution delta = log(p*/p0) = A p0^2 e^{2 delta} (lp0 + delta) + B p0^2 e^{2 delta}
    delta = A * p0_sym**2 * lp0 + B * p0_sym**2
    for _ in range(2):
        rhs = A * p0_sym**2 * sp.exp(2 * delta) * (lp0 + delta) + B * p0_sym**2 * sp.exp(2 * delta)
        delta = sp.series(rhs, p0_sym, 0, 5).removeO()
    c_p4_lp0_2 = sp.simplify(sp.diff(sp.expand(delta).coeff(p0_sym, 4), lp0, 2) / 2)
    assert sp.simplify(c_p4_lp0_2 - 2 * A**2) == 0, f"Expected 2*A^2, got {c_p4_lp0_2}"
    print(f"3. Exact p^4 log^2 p cancellation in p* and +{c_p4_lp0_2} p0^4 log^2 p0: PASS")


def verify_digamma_identity():
    # Verify 2*gamma + psi((sigma-1/2)/2) + psi((sigma+3/2)/2) == 4 - 6*log(2) + (-1)^sigma * pi
    for sigma in (0, 1):
        a1 = sp.Rational(2 * sigma - 1, 4)
        a2 = sp.Rational(2 * sigma + 3, 4)
        lhs = 2 * sp.EulerGamma + sp.digamma(a1) + sp.digamma(a2)
        rhs = 4 - 6 * sp.log(2) + ((-1) ** sigma) * sp.pi
        diff = sp.simplify(lhs - rhs)
        assert diff == 0, f"Digamma identity failed for sigma={sigma}: diff={diff}"
    print("4. Near-critical SymPy digamma identity 4 - 6 log 2 + (-1)^sigma pi: PASS")


def verify_phase_condition_numerics():
    mp.mp.dps = 50
    eig_rows = list(csv.DictReader(open(r"C:\projects\cm\quant\eigenvalues.csv", encoding="utf-8")))
    coeff_rows = {(r["g"], int(r["sigma"])): r for r in csv.DictReader(open(r"C:\projects\cm\quant\coefficients.csv", encoding="utf-8"))}

    # Check phase identity and |arg Z(p*) + pi*n| vs p*^4 |log p*|
    print("5. Numerical phase verification arg(A_{sigma,-} C_+) + theta_sigma + s log 2 and arg Z(p*) + pi*n:")
    for g_str in ["0.5", "1", "2", "5"]:
        g = mp.mpf(g_str)
        s = mp.sqrt(g - mp.mpf("0.25"))
        C_minus = mp.mpf("0.5") * mp.gamma(1j * s) * mp.power(2, 1j * s)
        C_plus = mp.conj(C_minus)
        for sigma in (0, 1):
            A_minus = (
                mp.gamma(sigma + mp.mpf("0.5"))
                * mp.gamma(-1j * s)
                / (
                    mp.gamma((sigma - mp.mpf("0.5") - 1j * s) / 2)
                    * mp.gamma((sigma + mp.mpf("1.5") - 1j * s) / 2)
                )
            )
            # Determine continuous theta_sigma(s) consistent with p0 = 2 exp((theta_sigma - pi*n)/s)
            rows_gs = [r for r in eig_rows if r["g"] == g_str and int(r["sigma"]) == sigma]
            r5 = [r for r in rows_gs if int(r["n"]) == 5][0]
            n_val = int(r5["n"])
            p0 = mp.mpf(r5["p0"])
            p_star = mp.mpf(r5["p_m1"])
            theta_from_p0 = s * mp.log(p0 / 2) + mp.pi * n_val
            # Check arg(Gamma(i*s)/A_minus) == theta_from_p0 (mod 2*pi)
            phase_ratio = mp.arg(mp.gamma(1j * s) / A_minus)
            mod_diff1 = abs((theta_from_p0 - phase_ratio + mp.pi) % (2 * mp.pi) - mp.pi)
            assert mod_diff1 < mp.mpf("1e-35"), f"theta mismatch: {mod_diff1}"

            # Check arg(A_minus * C_plus) == -theta_from_p0 - s*log(2) (mod 2*pi)
            arg_AC = mp.arg(A_minus * C_plus)
            target_arg = -theta_from_p0 - s * mp.log(2)
            mod_diff2 = abs((arg_AC - target_arg + mp.pi) % (2 * mp.pi) - mp.pi)
            assert mod_diff2 < mp.mpf("1e-35"), f"arg(AC+) mismatch: {mod_diff2}"

            # Check phase error of Z_approx(p*) vs -pi*n (modulo 2*pi)
            A_log = mp.mpf(coeff_rows[(g_str, sigma)]["A_log"])
            B_sig = mp.mpf(coeff_rows[(g_str, sigma)]["B_sigma"])
            # Leading + O(p*^2 log p*) + O(p*^2) approximation to Im(D_{sigma,-}^I + D_+^O + c_+ log p*)
            # Notice from main quantization: -Im(c_+ log p* + D_I + D_O)/s = A*log p* + B_sigma
            # Therefore arg(Z(p*)) = -theta_sigma - s*log(2) + s*log(p*) - s*(A*p*^2*log p* + B_sigma*p*^2) + O(p*^4 |log p*|)
            arg_Z_est = (
                -theta_from_p0
                - s * mp.log(2)
                + s * mp.log(p_star)
                - s * (A_log * p_star**2 * mp.log(p_star) + B_sig * p_star**2)
            )
            phase_res = (arg_Z_est + mp.pi * n_val + mp.pi) % (2 * mp.pi) - mp.pi
            scale4 = abs(phase_res) / (s * p_star**4 * abs(mp.log(p_star)))
            print(
                f"   g={g_str:>3} sigma={sigma} n={n_val}: "
                f"mod_diff={mp.nstr(mod_diff2, 3)}, "
                f"|argZ_est + pi*n|/(s p*^4 |log p*|) = {mp.nstr(scale4, 5)}"
            )


if __name__ == "__main__":
    verify_ode_sign_and_degree4()
    verify_digamma_identity()
    verify_phase_condition_numerics()
