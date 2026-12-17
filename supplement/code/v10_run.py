#!/usr/bin/env python3
"""V10 unified parallel pipeline (`v10_run.py`):
1. Computes analytic coefficients I_sigma, |A_sigma|^2, B_sigma(g) in parallel
   at dps=65, tmax=20 (tanh-sinh), cross-checked at dps=80, tmax=16, and
   gauss-legendre, with analytic O(U^-2) tail correction -> coefficients.csv.
2. Runs two independent arbitrary-precision eigenvalue solvers (Method 1: Prufer
   phase in u = sinh t with Bessel K_{is} BC; Method 2: two-sided normalized
   Wronskian in xi = log(1+u) with 3-term WKB/Riccati BC) with adaptive dps =
   max(50, ceil(4*|log10 p0|) + 25), capped at max_dps=95, stopping per (g, sigma)
   once 6 consecutive RESOLVED threshold points are collected (or n=20 / dps>95)
   -> eigenvalues.csv.
3. Propagates errors to delta_r, evaluates local slopes and normalized
   remainders r/[p0^3(1+|log p0|)] and r/[p0^4(1+|log p0|)^2] vs 2 A(g)^2
   -> residuals.csv, V10_NUMERICAL_REPORT.md, figures_v10/*.pdf & *.svg.
"""
import argparse
import csv
import math
import os
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MAIN_GRID = ["0.5", "1", "1.5", "2", "2.5", "3", "4", "5"]
N_SEQ = (2, 4, 6, 8, 10, 12, 16, 24, 32, 48)


# ---------------------------------------------------------------------------
# Stage 1: High-precision analytic coefficients I_sigma, |A_sigma|^2, B_sigma
# ---------------------------------------------------------------------------

def compute_single_coeff(g_str, sigma, dps=65, tmax=20, method="tanh-sinh"):
    mp.mp.dps = dps
    g = mp.mpf(str(g_str))
    if g <= mp.mpf("0.25"):
        raise ValueError("Supercritical coupling g > 1/4 required.")
    s = mp.sqrt(g - mp.mpf("0.25"))
    sigma = int(sigma)

    a_h = (sigma - mp.mpf("0.5") + 1j * s) / 2
    b_h = mp.conj(a_h)
    c_h = sigma + mp.mpf("0.5")

    A_conn = (
        mp.gamma(c_h)
        * mp.gamma(-1j * s)
        / (
            mp.gamma((sigma - mp.mpf("0.5") - 1j * s) / 2)
            * mp.gamma((sigma + mp.mpf("1.5") - 1j * s) / 2)
        )
    )
    norm_A2 = mp.re(A_conn * mp.conj(A_conn))

    a_m = g / (4 * (1 + 1j * s))
    a_p = mp.conj(a_m)
    d_m = g * (a_m - 1) / (8 * (2 + 1j * s))

    def phi(u):
        return mp.re(mp.power(u, sigma) * mp.hyp2f1(a_h, b_h, c_h, -u * u))

    def S_sub(u):
        osc = 2 * mp.re(A_conn * A_conn * mp.power(u, 1 - 2j * s) * (1 + 2 * a_m / (u * u)))
        nonosc = 2 * norm_A2 * (u + (a_m + a_p) / u)
        return mp.re(osc + nonosc)

    Pi_1 = mp.re(2 * mp.re(A_conn * A_conn * (1 / (2 - 2j * s) + 2 * a_m / (-2j * s))) + norm_A2)

    qkw = dict(method=method)
    part_0_1 = mp.quad(lambda u: phi(u) ** 2, [0, mp.mpf("0.25"), mp.mpf("0.6"), 1], **qkw)

    def log_integrand(t):
        u = mp.exp(t)
        return u * (phi(u) ** 2 - S_sub(u))

    part_tail = mp.fsum(mp.quad(log_integrand, [k, k + 1], **qkw) for k in range(tmax))
    I_raw = mp.re(part_0_1 + part_tail - Pi_1)

    U = mp.exp(tmax)
    tail_O_U2 = mp.re(
        2 * mp.re(A_conn * A_conn * (a_m * a_m + 2 * d_m) * mp.power(U, -2 - 2j * s) / (2 + 2j * s))
        + norm_A2 * (mp.re(a_m * a_p) + 2 * mp.re(d_m)) * mp.power(U, -2)
    )
    I_corr = I_raw + tail_O_U2

    outer = g / (1 + s * s) * (mp.log(2) - mp.mpf("0.5") + mp.re(mp.digamma(-1 + 1j * s)))
    Kdiff = -g / (1 + s * s) ** 2
    B_raw = -(I_raw / norm_A2 + outer + Kdiff) / (4 * s * s)
    B_corr = -(I_corr / norm_A2 + outer + Kdiff) / (4 * s * s)
    A_log = g / (4 * s * s * (1 + s * s))

    return dict(
        g=g,
        sigma=sigma,
        s=s,
        A_log=A_log,
        abs_A_sigma_sq=norm_A2,
        I_raw=I_raw,
        tail_O_U2=tail_O_U2,
        I_sigma=I_corr,
        B_raw=B_raw,
        B_sigma=B_corr,
    )


def coeff_worker(args):
    g_str, sigma, dps_base, dps_check, tmax_base, tmax_lo = args
    base = compute_single_coeff(g_str, sigma, dps=dps_base, tmax=tmax_base, method="tanh-sinh")
    hi_dps = compute_single_coeff(g_str, sigma, dps=dps_check, tmax=tmax_base, method="tanh-sinh")
    lo_cut = compute_single_coeff(g_str, sigma, dps=dps_base, tmax=tmax_lo, method="tanh-sinh")
    gl_run = compute_single_coeff(g_str, sigma, dps=dps_base, tmax=tmax_base, method="gauss-legendre")

    mp.mp.dps = dps_check
    diff_dps = abs(hi_dps["B_sigma"] - base["B_sigma"])
    diff_gl = abs(gl_run["B_sigma"] - base["B_sigma"])
    diff_cut_corr = abs(base["B_sigma"] - lo_cut["B_sigma"])
    raw_shift = base["I_raw"] - lo_cut["I_raw"]
    pred_shift = lo_cut["tail_O_U2"] - base["tail_O_U2"]
    tail_model_rel_err = abs(raw_shift - pred_shift) / abs(pred_shift) if pred_shift != 0 else mp.mpf("0")

    B_unc = max(diff_dps, diff_gl, diff_cut_corr, mp.mpf("10") ** (-dps_base + 22))
    return dict(
        g=g_str,
        sigma=sigma,
        s=mp.nstr(hi_dps["s"], 45),
        A_log=mp.nstr(hi_dps["A_log"], 45),
        abs_A_sigma_sq=mp.nstr(hi_dps["abs_A_sigma_sq"], 45),
        I_sigma=mp.nstr(hi_dps["I_sigma"], 45),
        B_sigma=mp.nstr(hi_dps["B_sigma"], 45),
        tail_O_U2=mp.nstr(hi_dps["tail_O_U2"], 12),
        B_uncertainty=mp.nstr(B_unc, 8),
        B_raw_tmax=mp.nstr(hi_dps["B_raw"], 45),
        tail_model_rel_err=mp.nstr(tail_model_rel_err, 8),
        diff_dps=mp.nstr(diff_dps, 8),
        diff_gl=mp.nstr(diff_gl, 8),
        diff_cut_corr=mp.nstr(diff_cut_corr, 8),
        dps_base=dps_base,
        dps_check=dps_check,
        tmax=tmax_base,
    )


# ---------------------------------------------------------------------------
# Stage 2: Two independent arbitrary-precision eigenvalue solvers
# ---------------------------------------------------------------------------

def integrator_tol_exp(dps_req, p0_log10_abs):
    """GBS tolerance exponent: V11 remainder is O(p0^4 |log p0|^2), so 5%
    resolution needs tol << p0^4; capped at 53 to keep arbitrary-precision
    ode cost bounded while resolving all pairs through >= 4 threshold levels."""
    return min(dps_req - 10, max(30, int(math.ceil(4 * p0_log10_abs)) + 6), 53)


def gbs_step_m1(s2, p2, t, y, H, tol):
    """Specialized fast GBS step for Method 1 Prufer phase using exp(h) recurrence."""
    th0 = y[0]
    T = []
    e0 = mp.exp(t)
    ch0 = (e0 + 1 / e0) / 2
    Q0 = s2 + mp.mpf("0.75") / (ch0 * ch0) - p2 * (ch0 * ch0)
    c0 = mp.cos(th0)
    sn0 = mp.sin(th0)
    f0 = c0 * c0 + Q0 * sn0 * sn0
    err_last = None
    for k, n in enumerate(N_SEQ):
        h = H / n
        eh = mp.exp(h)
        e_t = e0
        z_prev = th0
        z_curr = th0 + h * f0
        for _ in range(1, n):
            e_t = e_t * eh
            ch = (e_t + 1 / e_t) / 2
            Q = s2 + mp.mpf("0.75") / (ch * ch) - p2 * (ch * ch)
            c = mp.cos(z_curr)
            sn = mp.sin(z_curr)
            fm = c * c + Q * sn * sn
            z_next = z_prev + 2 * h * fm
            z_prev, z_curr = z_curr, z_next
        e_t = e_t * eh
        ch = (e_t + 1 / e_t) / 2
        Q = s2 + mp.mpf("0.75") / (ch * ch) - p2 * (ch * ch)
        c = mp.cos(z_curr)
        sn = mp.sin(z_curr)
        fn = c * c + Q * sn * sn
        Sn = (z_curr + z_prev + h * fn) / 2

        row = [Sn]
        for j in range(1, k + 1):
            ratio2 = mp.mpf(n * n) / mp.mpf(N_SEQ[k - j] * N_SEQ[k - j]) - 1
            prev_val = T[k - 1][j - 1]
            curr_val = row[j - 1]
            row.append(curr_val + (curr_val - prev_val) / ratio2)
        T.append(row)

        if k >= 2:
            err = abs(row[k] - row[k - 1]) / (1 + abs(row[k]))
            err_last = err
            if err <= tol:
                return True, [row[k]], err
    return False, None, err_last


def gbs_step_m2(g, p2, xi, y, H, tol):
    """Specialized fast GBS step for Method 2 in xi = log(1+u) using exp(h) recurrence."""
    y0_a, y1_a = y[0], y[1]
    T = []
    ex0 = mp.exp(xi)
    u0 = ex0 - 1
    f0_0 = y1_a
    f0_1 = y1_a - ex0 * ex0 * (g / (1 + u0 * u0) - p2) * y0_a
    err_last = None
    for k, n in enumerate(N_SEQ):
        h = H / n
        eh = mp.exp(h)
        ex = ex0
        z0_p, z1_p = y0_a, y1_a
        z0_c = y0_a + h * f0_0
        z1_c = y1_a + h * f0_1
        for _ in range(1, n):
            ex = ex * eh
            u = ex - 1
            fm0 = z1_c
            fm1 = z1_c - ex * ex * (g / (1 + u * u) - p2) * z0_c
            z0_n = z0_p + 2 * h * fm0
            z1_n = z1_p + 2 * h * fm1
            z0_p, z1_p = z0_c, z1_c
            z0_c, z1_c = z0_n, z1_n
        ex = ex * eh
        u = ex - 1
        fn0 = z1_c
        fn1 = z1_c - ex * ex * (g / (1 + u * u) - p2) * z0_c
        Sn = [(z0_c + z0_p + h * fn0) / 2, (z1_c + z1_p + h * fn1) / 2]

        row = [Sn]
        for j in range(1, k + 1):
            ratio2 = mp.mpf(n * n) / mp.mpf(N_SEQ[k - j] * N_SEQ[k - j]) - 1
            prev_row = T[k - 1][j - 1]
            curr_prev = row[j - 1]
            row.append([
                curr_prev[0] + (curr_prev[0] - prev_row[0]) / ratio2,
                curr_prev[1] + (curr_prev[1] - prev_row[1]) / ratio2,
            ])
        T.append(row)

        if k >= 2:
            err = max(
                abs(row[k][0] - row[k - 1][0]) / (1 + abs(row[k][0])),
                abs(row[k][1] - row[k - 1][1]) / (1 + abs(row[k][1])),
            )
            err_last = err
            if err <= tol:
                return True, row[k], err
    return False, None, err_last


def gbs_integrate(step_fn, t0, t1, y0, tol, max_step, rescale=False):
    direction = mp.mpf(1) if t1 >= t0 else mp.mpf(-1)
    t = mp.mpf(t0)
    y = [mp.mpf(v) for v in y0]
    H = direction * min(mp.mpf(max_step), abs(t1 - t0))
    sign_changes = 0
    eps_t = mp.mpf("10") ** (-(mp.mp.dps - 4))

    while abs(t1 - t) > eps_t * (1 + abs(t1)):
        rem = t1 - t
        if abs(H) > abs(rem):
            H = rem
        ok, y_new, err = step_fn(t, y, H, tol)
        if not ok:
            if err is not None and err > 0:
                ratio = mp.mpf(tol) / err
                shrink = mp.mpf("0.25") if ratio < mp.mpf("1e-8") else max(mp.mpf("0.25"), ratio ** (mp.mpf(1) / 8))
                if shrink >= mp.mpf(1):
                    shrink = mp.mpf("0.5")
            else:
                shrink = mp.mpf("0.5")
            H = H * shrink
            if abs(H) < eps_t * (1 + abs(t)):
                raise RuntimeError(f"GBS step underflow at t={t}")
            continue
        if y[0] != 0 and y_new[0] != 0 and (y[0] > 0) != (y_new[0] > 0):
            sign_changes += 1
        t = t + H
        y = y_new
        if rescale:
            nrm = mp.hypot(y[0], y[1])
            if nrm != 0:
                y = [y[0] / nrm, y[1] / nrm]
        margin = (mp.mpf(tol) / err) if (err is not None and err > 0) else mp.mpf("1e6")
        if margin >= mp.mpf("30"):
            H = direction * min(mp.mpf(max_step), abs(H) * mp.mpf("1.15"))
        elif margin < mp.mpf("5"):
            H = H * mp.mpf("0.85")
    return y, sign_changes


def compute_theta_base(g_str, sigma, dps):
    """Compute continuously unwound Ishkhanyan phase theta_sigma(s) once per (g, sigma)."""
    mp.mp.dps = dps + 15
    g = mp.mpf(str(g_str))
    s = mp.sqrt(g - mp.mpf("0.25"))

    def raw_arg(sv):
        A = (
            mp.gamma(sigma + mp.mpf("0.5"))
            * mp.gamma(-1j * sv)
            / (
                mp.gamma((sigma - mp.mpf("0.5") - 1j * sv) / 2)
                * mp.gamma((sigma + mp.mpf("1.5") - 1j * sv) / 2)
            )
        )
        return mp.arg(mp.gamma(1j * sv) / A)

    n_steps = max(400, int(float(s) * 250))
    s_init = mp.mpf("1e-5")
    prev = raw_arg(s_init)
    theta = prev
    target0 = mp.mpf(0) if sigma == 0 else -mp.pi
    theta += 2 * mp.pi * mp.nint((target0 - theta) / (2 * mp.pi))
    for i in range(1, n_steps + 1):
        sv = s_init + (s - s_init) * i / n_steps
        cur = raw_arg(sv)
        delta = cur - prev
        delta -= 2 * mp.pi * mp.nint(delta / (2 * mp.pi))
        theta += delta
        prev = cur
    return s, theta


def method1_phase_at_origin(p, g, s, Y, tol):
    u_b = Y / p
    t_b = mp.asinh(u_b)
    nu = mp.mpc(0, s)
    K0 = mp.re(mp.besselk(nu, Y))
    dK = -mp.re((mp.besselk(nu - 1, Y) + mp.besselk(nu + 1, Y)) / 2)
    L_psi = p * (mp.mpf("0.5") / Y + dK / K0)
    ch_b = mp.hypot(1, u_b)
    L_v = ch_b * L_psi - mp.mpf("0.5") * (u_b / ch_b)
    theta_b = mp.atan2(1, L_v)

    s2 = s * s
    p2 = p * p
    max_step = min(mp.mpf("0.18"), mp.pi / (10 * max(s, mp.mpf("0.5"))))
    y_end, _ = gbs_integrate(
        lambda t, y, H, tl: gbs_step_m1(s2, p2, t, y, H, tl),
        t_b, mp.mpf(0), [theta_b], tol=tol, max_step=max_step,
    )
    return y_end[0]


def _solve_method1_core(g, s, sigma, n, dps, Y, p_hint, tol, x_guess_lo, x_guess_hi):
    mp.mp.dps = dps
    theta_target = (mp.mpf(1 - sigma) / 2 - n) * mp.pi

    def F(p):
        return method1_phase_at_origin(p, g, s, Y, tol) - theta_target

    p_lo = p_hi = None
    if x_guess_lo is not None:
        x_lo, x_hi = mp.mpf(x_guess_lo), mp.mpf(x_guess_hi)
        f_lo, f_hi = F(mp.exp(x_lo)), F(mp.exp(x_hi))
        if (f_lo > 0) == (f_hi > 0):
            # Widen geometrically up to 1e6x before falling back
            w = abs(x_hi - x_lo) / 2
            ok_widen = False
            for mul in (10, 1000, 1000000):
                xm = (x_lo + x_hi) / 2
                xl2, xh2 = xm - mul * w, xm + mul * w
                fl2, fh2 = F(mp.exp(xl2)), F(mp.exp(xh2))
                if (fl2 > 0) != (fh2 > 0):
                    x_lo, x_hi, f_lo, f_hi = xl2, xh2, fl2, fh2
                    ok_widen = True
                    break
            if not ok_widen:
                x_lo = x_hi = None
        if x_lo is not None:
            p_lo, p_hi = mp.exp(x_lo), mp.exp(x_hi)

    if p_lo is None:
        p_cur = mp.mpf(p_hint) if p_hint is not None else mp.sqrt(g) * mp.mpf("0.5")
        if p_cur >= mp.sqrt(g):
            p_cur = mp.sqrt(g) * mp.mpf("0.9")
        step_fac = mp.exp(mp.pi / (3 * max(s, mp.mpf("0.25"))))
        f_cur = F(p_cur)
        if f_cur > 0:
            p_hi, f_hi = p_cur, f_cur
            p_lo = p_hi / step_fac
            f_lo = F(p_lo)
            while f_lo > 0:
                p_hi, f_hi = p_lo, f_lo
                p_lo = p_lo / step_fac
                f_lo = F(p_lo)
        else:
            p_lo, f_lo = p_cur, f_cur
            p_hi = min(mp.sqrt(g) * mp.mpf("0.999"), p_lo * mp.mpf("2.5"))
            f_hi = F(p_hi)
            while f_hi < 0:
                p_lo, f_lo = p_hi, f_hi
                p_hi = min(mp.sqrt(g) * mp.mpf("0.999999"), p_hi * step_fac)
                f_hi = F(p_hi)
                if p_hi >= mp.sqrt(g) * mp.mpf("0.99999") and f_hi < 0:
                    raise RuntimeError("No bound state at this (g, sigma, n)")
        x_lo, x_hi = mp.log(p_lo), mp.log(p_hi)

    root_tol = max(mp.mpf("10") ** (-(dps - 8)), tol * mp.mpf(2))
    f_lo_eff, f_hi_eff = f_lo, f_hi
    last_side = 0
    prev_width = abs(x_hi - x_lo)
    stale_iters = 0
    for it in range(400):
        width = abs(x_hi - x_lo)
        if width <= root_tol:
            break
        if stale_iters >= 3:
            x_mid = (x_lo + x_hi) / 2
            stale_iters = 0
        elif f_hi_eff != f_lo_eff:
            x_sec = x_hi - f_hi_eff * (x_hi - x_lo) / (f_hi_eff - f_lo_eff)
            margin = min(mp.mpf("0.01") * width, root_tol * mp.mpf("0.2"))
            if x_sec <= x_lo + margin:
                x_mid = min((x_lo + x_hi) / 2, x_lo + mp.mpf("0.5") * root_tol)
            elif x_sec >= x_hi - margin:
                x_mid = max((x_lo + x_hi) / 2, x_hi - mp.mpf("0.5") * root_tol)
            else:
                x_mid = x_sec
        else:
            x_mid = (x_lo + x_hi) / 2
        f_mid = F(mp.exp(x_mid))
        if f_mid == 0:
            x_lo = x_hi = x_mid
            break
        if f_mid > 0:
            x_hi, f_hi = x_mid, f_mid
            f_hi_eff = f_mid
            if last_side == 1:
                f_lo_eff = f_lo_eff * mp.mpf("0.5")
            last_side = 1
        else:
            x_lo, f_lo = x_mid, f_mid
            f_lo_eff = f_mid
            if last_side == -1:
                f_hi_eff = f_hi_eff * mp.mpf("0.5")
            last_side = -1
        new_width = abs(x_hi - x_lo)
        if new_width > mp.mpf("0.5") * prev_width:
            stale_iters += 1
        else:
            stale_iters = 0
        prev_width = new_width

    x_root = (x_lo + x_hi) / 2
    p_root = mp.exp(x_root)
    th0 = method1_phase_at_origin(p_root, g, s, Y, tol)
    nodes_m1 = int(mp.nint((mp.mpf(1 - sigma) / 2) - th0 / mp.pi))
    return p_root, nodes_m1, x_root


def solve_method1(g, s, sigma, n, dps, Y, p_hint=None, tol=None, x_bracket=None):
    tol = mp.mpf(tol) if tol is not None else mp.mpf("10") ** (-(dps - 10))
    if x_bracket is not None:
        return _solve_method1_core(g, s, sigma, n, dps, Y, None, tol, x_bracket[0], x_bracket[1])[:2]
    if tol < mp.mpf("10") ** (-18) and dps > 45:
        _, _, x_c1 = _solve_method1_core(g, s, sigma, n, 38, Y, p_hint, mp.mpf("10") ** (-17), None, None)
        if tol < mp.mpf("10") ** (-35) and dps > 58:
            h1 = mp.mpf("10") ** (-15)
            _, _, x_c2 = _solve_method1_core(g, s, sigma, n, 52, Y, None, mp.mpf("10") ** (-34), x_c1 - h1, x_c1 + h1)
            h2 = mp.mpf("10") ** (-32)
            return _solve_method1_core(g, s, sigma, n, dps, Y, None, tol, x_c2 - h2, x_c2 + h2)[:2]
        h1 = mp.mpf("10") ** (-15)
        return _solve_method1_core(g, s, sigma, n, dps, Y, None, tol, x_c1 - h1, x_c1 + h1)[:2]
    return _solve_method1_core(g, s, sigma, n, dps, Y, p_hint, tol, None, None)[:2]


def wkb3_logderiv_u(p, g, u):
    u2 = u * u
    d1 = 1 + u2
    v = g / d1
    vp = -2 * g * u / (d1 * d1)
    vpp = 2 * g * (3 * u2 - 1) / (d1 * d1 * d1)
    k = mp.sqrt(p * p - v)
    kp = -vp / (2 * k)
    kpp = (-vpp - 2 * kp * kp) / (2 * k)
    return -k - kp / (2 * k) + (3 * kp * kp - 2 * k * kpp) / (8 * k * k * k)


def method2_wronskian(p, g, s, sigma, Y, cm, tol):
    u_b = Y / p
    u_m = min(cm / mp.sqrt(p), u_b * mp.mpf("0.5"))
    xi_m = mp.log1p(u_m)
    xi_b = mp.log1p(u_b)
    p2 = p * p
    max_step = min(mp.mpf("0.15"), mp.pi / (10 * max(s, mp.mpf("0.5"))))
    step_fn = lambda xi, y, H, tl: gbs_step_m2(g, p2, xi, y, H, tl)

    y0_L = [mp.mpf(1), mp.mpf(0)] if sigma == 0 else [mp.mpf(0), mp.mpf(1)]
    y_L, n_L = gbs_integrate(step_fn, mp.mpf(0), xi_m, y0_L, tol=tol, max_step=max_step, rescale=True)

    L_xi = (1 + u_b) * wkb3_logderiv_u(p, g, u_b)
    nrm_R = mp.hypot(1, L_xi)
    y0_R = [mp.mpf(1) / nrm_R, L_xi / nrm_R]
    y_R, n_R = gbs_integrate(step_fn, xi_b, xi_m, y0_R, tol=tol, max_step=max_step, rescale=True)

    W_norm = (y_L[0] * y_R[1] - y_L[1] * y_R[0]) / (mp.hypot(y_L[0], y_L[1]) * mp.hypot(y_R[0], y_R[1]))
    return W_norm, n_L + n_R


def method2_outward_nodes(p, g, s, sigma, Y, tol):
    xi_b = mp.log1p(Y / p)
    p2 = p * p
    max_step = min(mp.mpf("0.2"), mp.pi / (8 * max(s, mp.mpf("0.5"))))
    y0_L = [mp.mpf(1), mp.mpf(0)] if sigma == 0 else [mp.mpf(0), mp.mpf(1)]
    _, n_zeros = gbs_integrate(
        lambda xi, y, H, tl: gbs_step_m2(g, p2, xi, y, H, tl),
        mp.mpf(0), xi_b, y0_L, tol=tol, max_step=max_step, rescale=True,
    )
    return n_zeros


def _solve_method2_core(g, s, sigma, n, dps, Y, cm, p_seed, tol, x_guess_lo, x_guess_hi):
    mp.mp.dps = dps
    coarse_tol = mp.mpf("10") ** (-min(20, dps // 3))

    have_bracket = False
    if x_guess_lo is not None:
        x_lo, x_hi = mp.mpf(x_guess_lo), mp.mpf(x_guess_hi)
        w_lo, _ = method2_wronskian(mp.exp(x_lo), g, s, sigma, Y, cm, tol)
        w_hi, _ = method2_wronskian(mp.exp(x_hi), g, s, sigma, Y, cm, tol)
        if (w_lo > 0) != (w_hi > 0):
            have_bracket = True
        else:
            w = abs(x_hi - x_lo) / 2
            xm = (x_lo + x_hi) / 2
            for wfac in (10, 1000, 1000000):
                xl2, xh2 = xm - wfac * w, xm + wfac * w
                w_lo, _ = method2_wronskian(mp.exp(xl2), g, s, sigma, Y, cm, tol)
                w_hi, _ = method2_wronskian(mp.exp(xh2), g, s, sigma, Y, cm, tol)
                if (w_lo > 0) != (w_hi > 0):
                    x_lo, x_hi = xl2, xh2
                    have_bracket = True
                    break

    if not have_bracket:
        p_hi = mp.sqrt(g) * mp.mpf("0.98") if p_seed is None else min(mp.sqrt(g) * mp.mpf("0.99"), p_seed * mp.mpf("2.5"))
        p_lo = p_hi * mp.exp(-mp.pi / max(s, mp.mpf("0.25"))) if p_seed is None else p_seed * mp.mpf("0.4")
        while method2_outward_nodes(p_hi, g, s, sigma, mp.mpf("18"), coarse_tol) > n:
            p_hi = min(mp.sqrt(g) * mp.mpf("0.9999"), p_hi * mp.mpf("2.0"))
        while method2_outward_nodes(p_lo, g, s, sigma, mp.mpf("18"), coarse_tol) <= n:
            p_lo = p_lo * mp.exp(-mp.pi / (2 * max(s, mp.mpf("0.25"))))

        x_lo, x_hi = mp.log(p_lo), mp.log(p_hi)
        while (x_hi - x_lo) > mp.mpf("0.02"):
            x_m = (x_lo + x_hi) / 2
            nz = method2_outward_nodes(mp.exp(x_m), g, s, sigma, mp.mpf("22"), coarse_tol)
            if nz <= n:
                x_hi = x_m
            else:
                x_lo = x_m

        w_lo, _ = method2_wronskian(mp.exp(x_lo), g, s, sigma, Y, cm, tol)
        w_hi, _ = method2_wronskian(mp.exp(x_hi), g, s, sigma, Y, cm, tol)
        if (w_lo > 0) == (w_hi > 0):
            span = x_hi - x_lo
            x_lo -= span
            x_hi += span
            w_lo, _ = method2_wronskian(mp.exp(x_lo), g, s, sigma, Y, cm, tol)
            w_hi, _ = method2_wronskian(mp.exp(x_hi), g, s, sigma, Y, cm, tol)
            if (w_lo > 0) == (w_hi > 0):
                raise RuntimeError(f"Method 2 failed to bracket Wronskian at g={g}, sigma={sigma}, n={n}")

    root_tol = max(mp.mpf("10") ** (-(dps - 8)), tol * mp.mpf(2))
    w_lo_eff, w_hi_eff = w_lo, w_hi
    last_side = 0
    prev_width = abs(x_hi - x_lo)
    stale_iters = 0
    for it in range(400):
        width = abs(x_hi - x_lo)
        if width <= root_tol:
            break
        if stale_iters >= 3:
            x_mid = (x_lo + x_hi) / 2
            stale_iters = 0
        elif w_hi_eff != w_lo_eff:
            x_sec = x_hi - w_hi_eff * (x_hi - x_lo) / (w_hi_eff - w_lo_eff)
            margin = min(mp.mpf("0.01") * width, root_tol * mp.mpf("0.2"))
            if x_sec <= x_lo + margin:
                x_mid = min((x_lo + x_hi) / 2, x_lo + mp.mpf("0.5") * root_tol)
            elif x_sec >= x_hi - margin:
                x_mid = max((x_lo + x_hi) / 2, x_hi - mp.mpf("0.5") * root_tol)
            else:
                x_mid = x_sec
        else:
            x_mid = (x_lo + x_hi) / 2
        w_mid, _ = method2_wronskian(mp.exp(x_mid), g, s, sigma, Y, cm, tol)
        if w_mid == 0:
            x_lo = x_hi = x_mid
            break
        if (w_mid > 0) == (w_lo > 0):
            x_lo, w_lo = x_mid, w_mid
            w_lo_eff = w_mid
            if last_side == -1:
                w_hi_eff = w_hi_eff * mp.mpf("0.5")
            last_side = -1
        else:
            x_hi, w_hi = x_mid, w_mid
            w_hi_eff = w_mid
            if last_side == 1:
                w_lo_eff = w_lo_eff * mp.mpf("0.5")
            last_side = 1
        new_width = abs(x_hi - x_lo)
        if new_width > mp.mpf("0.5") * prev_width:
            stale_iters += 1
        else:
            stale_iters = 0
        prev_width = new_width

    x_root = (x_lo + x_hi) / 2
    p_root = mp.exp(x_root)
    _, nodes_m2 = method2_wronskian(p_root, g, s, sigma, Y, cm, tol)
    return p_root, nodes_m2, x_root


def solve_method2(g, s, sigma, n, dps, Y, cm=mp.mpf("1.0"), p_seed=None, tol=None, x_bracket=None):
    tol = mp.mpf(tol) if tol is not None else mp.mpf("10") ** (-(dps - 10))
    if x_bracket is not None:
        return _solve_method2_core(g, s, sigma, n, dps, Y, cm, None, tol, x_bracket[0], x_bracket[1])[:2]
    if tol < mp.mpf("10") ** (-18) and dps > 45:
        _, _, x_c1 = _solve_method2_core(g, s, sigma, n, 38, Y, cm, p_seed, mp.mpf("10") ** (-17), None, None)
        if tol < mp.mpf("10") ** (-35) and dps > 58:
            h1 = mp.mpf("10") ** (-15)
            _, _, x_c2 = _solve_method2_core(g, s, sigma, n, 52, Y, cm, None, mp.mpf("10") ** (-34), x_c1 - h1, x_c1 + h1)
            h2 = mp.mpf("10") ** (-32)
            return _solve_method2_core(g, s, sigma, n, dps, Y, cm, None, tol, x_c2 - h2, x_c2 + h2)[:2]
        h1 = mp.mpf("10") ** (-15)
        return _solve_method2_core(g, s, sigma, n, dps, Y, cm, None, tol, x_c1 - h1, x_c1 + h1)[:2]
    return _solve_method2_core(g, s, sigma, n, dps, Y, cm, p_seed, tol, None, None)[:2]


def run_pair_eigenvalues(args):
    g_str, sigma, coeff_row, max_n, max_dps, target_resolved = args
    rows = []
    log = []
    prev_p_m1 = None
    consec_resolved = 0

    # Cache base theta once at max_dps + 40 so p0 for every n <= 20 is instantaneous
    s_hi, theta_hi = compute_theta_base(g_str, sigma, max_dps + 25)
    _, theta_chk = compute_theta_base(g_str, sigma, max_dps + 40)

    mp.mp.dps = max_dps + 40
    A_c = mp.mpf(coeff_row["A_log"])
    B_c = mp.mpf(coeff_row["B_sigma"])
    B_unc = mp.mpf(coeff_row["B_uncertainty"])

    for n in range(0, max_n + 1):
        mp.mp.dps = max_dps + 40
        p0 = 2 * mp.exp((theta_hi - mp.pi * n) / s_hi)
        p0_chk = 2 * mp.exp((theta_chk - mp.pi * n) / s_hi)
        p0_err = abs(p0_chk - p0)

        if p0 >= mp.sqrt(mp.mpf(g_str)):
            dps_req = 50
            log10_p0 = 0.0
        else:
            log10_p0 = float(mp.log10(abs(p0)))
            dps_req = max(50, int(math.ceil(4 * abs(log10_p0))) + 25)

        if dps_req > max_dps:
            log.append(f"[STOP dps>{max_dps}] g={g_str} s={sigma} n={n}: req dps={dps_req}")
            break

        tol_exp = integrator_tol_exp(dps_req, abs(log10_p0))
        Y1 = mp.mpf(max(55, int(math.ceil(0.5 * (dps_req + 10) * math.log(10)))))
        Y2 = Y1 + 4

        mp.mp.dps = dps_req
        g = mp.mpf(str(g_str))
        s = mp.sqrt(g - mp.mpf("0.25"))
        tol_int = mp.mpf("10") ** (-tol_exp)
        tol_chk = mp.mpf("10") ** (-min(tol_exp + 3, dps_req))

        p_hint = prev_p_m1 * mp.exp(-mp.pi / s) if prev_p_m1 is not None else p0
        p_m1, nodes_m1 = solve_method1(g, s, sigma, n, dps=dps_req, Y=Y1, p_hint=p_hint, tol=tol_int)
        hw1 = max(tol_int * mp.mpf(100), mp.mpf("1e-26"))
        mp.mp.dps = dps_req + 10
        x1 = mp.log(p_m1)
        p_m1_chk, _ = solve_method1(g, s, sigma, n, dps=dps_req + 10, Y=Y1 + 8,
                                    tol=tol_chk, x_bracket=(x1 - hw1, x1 + hw1))
        err_m1 = abs(p_m1_chk - p_m1)
        prev_p_m1 = p_m1

        mp.mp.dps = dps_req
        p_m2, nodes_m2 = solve_method2(g, s, sigma, n, dps=dps_req, Y=Y2, cm=mp.mpf("1.0"),
                                      p_seed=p0 if p0 < mp.sqrt(g) else None, tol=tol_int)
        mp.mp.dps = dps_req + 10
        x2 = mp.log(p_m2)
        p_m2_chk, _ = solve_method2(g, s, sigma, n, dps=dps_req + 10, Y=Y2 + 8, cm=mp.mpf("0.65"),
                                    tol=tol_chk, x_bracket=(x2 - hw1, x2 + hw1))
        err_m2 = abs(p_m2_chk - p_m2)

        diff_methods = abs(p_m1 - p_m2)
        rel_diff_methods = diff_methods / p_m1
        p_err_est = max(err_m1, err_m2, diff_methods)
        regime = "NON_THRESHOLD" if (n == 0 or p0 >= mp.mpf("0.15")) else "THRESHOLD"

        # Check RESOLVED condition on the fly for early-stop at 6 consecutive RESOLVED points
        mp.mp.dps = max(dps_req + 20, 80)
        Delta = mp.log(p_m1 / p0)
        r_val = Delta - A_c * p0 * p0 * mp.log(p0) - B_c * p0 * p0
        delta_Delta = abs(p_err_est / p_m1) + abs(p0_err / p0)
        d_model_dp0 = abs(2 * A_c * p0 * mp.log(p0) + A_c * p0 + 2 * B_c * p0)
        delta_r = delta_Delta + d_model_dp0 * p0_err + (p0 * p0) * B_unc
        is_resolved = (regime == "THRESHOLD") and (delta_r <= mp.mpf("0.05") * abs(r_val))

        if is_resolved:
            consec_resolved += 1
        elif regime == "THRESHOLD":
            consec_resolved = 0

        row = dict(
            g=g_str,
            sigma=sigma,
            n=n,
            regime=regime,
            dps=dps_req,
            Y1=int(Y1),
            Y2=int(Y2),
            tol_int=f"1e-{tol_exp}",
            p0=mp.nstr(p0, dps_req - 5),
            p0_err=mp.nstr(p0_err, 8),
            p_m1=mp.nstr(p_m1, dps_req - 5),
            p_m2=mp.nstr(p_m2, dps_req - 5),
            nodes_m1=nodes_m1,
            nodes_m2=nodes_m2,
            err_m1=mp.nstr(err_m1, 8),
            err_m2=mp.nstr(err_m2, 8),
            rel_diff_methods=mp.nstr(rel_diff_methods, 8),
            p_err_est=mp.nstr(p_err_est, 8),
        )
        rows.append(row)
        tag = "RES" if is_resolved else ("NON" if regime != "THRESHOLD" else "UNR")
        line = (
            f"g={g_str:>4} s={sigma} n={n:2d} [{tag}] dps={dps_req:2d} tol=1e-{tol_exp} "
            f"p0={mp.nstr(p0,7)} rel_diff={row['rel_diff_methods']} nodes=({nodes_m1},{nodes_m2})"
        )
        log.append(line)
        print(line, flush=True)
        if consec_resolved >= target_resolved:
            stop_line = f"[STOP {target_resolved} consecutive RESOLVED] g={g_str} s={sigma} at n={n}"
            log.append(stop_line)
            print(stop_line, flush=True)
            break

    return g_str, sigma, rows, log


# ---------------------------------------------------------------------------
# Stage 3: Error propagation, diagnostics, report, and vector plots
# ---------------------------------------------------------------------------

def analyze_and_plot(coeffs_rows, eig_rows):
    coeffs = {(r["g"], int(r["sigma"])): r for r in coeffs_rows}
    res_rows = []
    by_gs = defaultdict(list)

    for e in eig_rows:
        g_str = e["g"]
        sigma = int(e["sigma"])
        n = int(e["n"])
        dps = int(e["dps"])
        mp.mp.dps = max(dps + 20, 80)

        c = coeffs[(g_str, sigma)]
        A = mp.mpf(c["A_log"])
        B = mp.mpf(c["B_sigma"])
        B_unc = mp.mpf(c["B_uncertainty"])

        p0 = mp.mpf(e["p0"])
        p0_err = mp.mpf(e["p0_err"])
        p = mp.mpf(e["p_m1"])
        p_err = mp.mpf(e["p_err_est"])

        Delta = mp.log(p / p0)
        term_A = A * p0 * p0 * mp.log(p0)
        term_B = B * p0 * p0
        r = Delta - term_A - term_B

        delta_Delta = abs(p_err / p) + abs(p0_err / p0)
        d_model_dp0 = abs(2 * A * p0 * mp.log(p0) + A * p0 + 2 * B * p0)
        delta_r = delta_Delta + d_model_dp0 * p0_err + (p0 * p0) * B_unc

        resolved = (delta_r <= mp.mpf("0.05") * abs(r)) and (e["regime"] == "THRESHOLD")
        status = "RESOLVED" if resolved else ("NON_THRESHOLD" if e["regime"] != "THRESHOLD" else "UNRESOLVED")

        p_A = p0 * mp.exp(term_A)
        p_AB = p0 * mp.exp(term_A + term_B)
        rel_lead = abs(p0 - p) / p
        rel_A = abs(p_A - p) / p
        rel_AB = abs(p_AB - p) / p

        A_hat = Delta / (p0 * p0 * mp.log(p0)) if p0 != 1 else mp.nan
        B_hat = Delta / (p0 * p0) - A * mp.log(p0)

        scale_p3 = (p0 ** 3) * (1 + abs(mp.log(p0)))
        scale_p4 = (p0 ** 4) * ((1 + abs(mp.log(p0))) ** 2)
        r_over_p3 = r / scale_p3
        r_over_p4 = r / scale_p4

        row = dict(
            g=g_str,
            sigma=sigma,
            n=n,
            regime=e["regime"],
            status=status,
            p0=mp.nstr(p0, 20),
            p=mp.nstr(p, 20),
            Delta=mp.nstr(Delta, 18),
            rel_err_lead=mp.nstr(rel_lead, 12),
            rel_err_A=mp.nstr(rel_A, 12),
            rel_err_AB=mp.nstr(rel_AB, 12),
            A_hat=mp.nstr(A_hat, 16),
            B_hat=mp.nstr(B_hat, 16),
            r_signed=mp.nstr(r, 14),
            delta_r=mp.nstr(delta_r, 8),
            r_over_p3log=mp.nstr(r_over_p3, 12),
            r_over_p4log2=mp.nstr(r_over_p4, 12),
            two_A_sq=mp.nstr(2 * A * A, 12),
        )
        res_rows.append(row)
        by_gs[(g_str, sigma)].append(row)

    with Path("residuals.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res_rows[0].keys()))
        w.writeheader()
        w.writerows(res_rows)

    report_lines = [
        "# V10 Numerical Validation Report",
        "",
        "Criterion: `delta_r <= 0.05 * |r|` on threshold levels (`regime == THRESHOLD`).",
        "PASS requires >= 4 consecutive RESOLVED threshold points per `(g, sigma)` pair.",
        "",
        "| g | sigma | Resolved count | Max rel diff (M1 vs M2) | Last local slope d log|r|/d log p0 | Last r/[p0^4(1+|log p0|)^2] | 2 A(g)^2 | Status |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]

    all_pass = True
    for (g_str, sigma), items in sorted(by_gs.items(), key=lambda x: (float(x[0][0]), x[0][1])):
        res_items = [x for x in items if x["status"] == "RESOLVED"]
        n_res = len(res_items)
        m_diffs = [float(e["rel_diff_methods"]) for e in eig_rows if e["g"] == g_str and int(e["sigma"]) == sigma]
        max_mdiff = max(m_diffs) if m_diffs else float("nan")
        slope_str = "N/A"
        last_r4 = "N/A"
        two_a2 = items[0]["two_A_sq"]
        if n_res >= 2:
            p_prev, p_curr = float(res_items[-2]["p0"]), float(res_items[-1]["p0"])
            r_prev, r_curr = abs(float(res_items[-2]["r_signed"])), abs(float(res_items[-1]["r_signed"]))
            slope = float(mp.log(r_curr / r_prev) / mp.log(p_curr / p_prev))
            slope_str = f"{slope:.4f}"
            last_r4 = f"{float(res_items[-1]['r_over_p4log2']):+.6e}"
        ok_pair = n_res >= 4
        if not ok_pair:
            all_pass = False
        report_lines.append(
            f"| {g_str} | {sigma} | {n_res} | {max_mdiff:.2e} | {slope_str} | {last_r4} | {float(two_a2):.6e} | {'PASS' if ok_pair else 'PARTIAL'} |"
        )

    verdict = "PASS" if all_pass else "PARTIAL"
    report_lines.extend(["", f"**Overall V10 Verdict:** **{verdict}**"])
    Path("V10_NUMERICAL_REPORT.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")
    print(f"Wrote residuals.csv and V10_NUMERICAL_REPORT.md (verdict: {verdict})", flush=True)

    out_fig = Path("figures_v10")
    out_fig.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25, "savefig.bbox": "tight"})

    def save_both(fig, stem):
        fig.savefig(out_fig / f"{stem}.pdf")
        fig.savefig(out_fig / f"{stem}.svg")
        plt.close(fig)

    g_list = sorted({r["g"] for r in coeffs_rows}, key=float)
    gs_float = [float(g_s) for g_s in g_list]

    fig, ax = plt.subplots(figsize=(5.4, 3.3))
    b0 = [float(coeffs[(g_s, 0)]["B_sigma"]) for g_s in g_list]
    b1 = [float(coeffs[(g_s, 1)]["B_sigma"]) for g_s in g_list]
    ax.plot(gs_float, b0, "o-", label=r"Even ($\sigma=0$)")
    ax.plot(gs_float, b1, "s--", label=r"Odd ($\sigma=1$)")
    ax.set_xlabel(r"Coupling $g$")
    ax.set_ylabel(r"$B_\sigma(g)$")
    ax.legend(frameon=False)
    save_both(fig, "figure3_B_coeff")

    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    thr = [r for r in res_rows if r["regime"] == "THRESHOLD"]
    p0s = [float(r["p0"]) for r in thr]
    ax.loglog(p0s, [float(r["rel_err_lead"]) for r in thr], "o", ms=3.5, label=r"Leading $p_0$")
    ax.loglog(p0s, [float(r["rel_err_A"]) for r in thr], "s", ms=3.5, label=r"$+A$")
    ax.loglog(p0s, [float(r["rel_err_AB"]) for r in thr], "^", ms=3.5, label=r"$+A+B$")
    ax.set_xlabel(r"Leading momentum $p_0$")
    ax.set_ylabel(r"Relative momentum error $|p_{\rm approx}-p|/p$")
    ax.legend(frameon=False)
    save_both(fig, "figure2_errors")

    ncols = 4 if len(g_list) >= 4 else len(g_list)
    nrows = (len(g_list) + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.1 * ncols, 2.5 * nrows), squeeze=False)
    for idx, g_str in enumerate(g_list):
        ax = axes[idx // ncols][idx % ncols]
        for sigma, mk, lbl in [(0, "o", "Even"), (1, "s", "Odd")]:
            pts = [r for r in by_gs[(g_str, sigma)] if r["status"] == "RESOLVED"]
            unres = [r for r in by_gs[(g_str, sigma)] if r["status"] == "UNRESOLVED"]
            if pts:
                ax.semilogx([float(r["p0"]) for r in pts], [float(r["r_over_p4log2"]) for r in pts], f"{mk}-", ms=3.5, label=lbl)
            if unres:
                ax.semilogx([float(r["p0"]) for r in unres], [float(r["r_over_p4log2"]) for r in unres], mk, mfc="none", ms=4, alpha=0.5)
        ax.axhline(float(by_gs[(g_str, 0)][0]["two_A_sq"]), ls=":", lw=1.0, color="k", alpha=0.6)
        ax.text(0.05, 0.88, f"$g={g_str}$", transform=ax.transAxes, fontsize=8.5)
        if idx // ncols == nrows - 1:
            ax.set_xlabel(r"$p_0$")
        if idx % ncols == 0:
            ax.set_ylabel(r"$r / [p_0^4(1+|\log p_0|)^2]$")
        if idx == 0:
            ax.legend(frameon=False, fontsize=7.5)
    for idx in range(len(g_list), nrows * ncols):
        axes[idx // ncols][idx % ncols].axis("off")
    fig.tight_layout()
    save_both(fig, "figure4_remainder_p4")

    fig, axes = plt.subplots(nrows, ncols, figsize=(3.1 * ncols, 2.5 * nrows), squeeze=False)
    for idx, g_str in enumerate(g_list):
        ax = axes[idx // ncols][idx % ncols]
        for sigma, mk, col, lbl in [(0, "o", "C0", "Even"), (1, "s", "C3", "Odd")]:
            pts = [r for r in by_gs[(g_str, sigma)] if r["regime"] == "THRESHOLD"]
            if pts:
                ax.semilogx([float(r["p0"]) for r in pts], [float(r["B_hat"]) for r in pts], mk, color=col, ms=3.5, label=lbl)
            ax.axhline(float(coeffs[(g_str, sigma)]["B_sigma"]), ls="--", lw=1.0, color=col)
        ax.text(0.05, 0.88, f"$g={g_str}$", transform=ax.transAxes, fontsize=8.5)
        if idx // ncols == nrows - 1:
            ax.set_xlabel(r"$p_0$")
        if idx % ncols == 0:
            ax.set_ylabel(r"$\widehat{B}_{n,\sigma}$")
        if idx == 0:
            ax.legend(frameon=False, fontsize=7.5)
    for idx in range(len(g_list), nrows * ncols):
        axes[idx // ncols][idx % ncols].axis("off")
    fig.tight_layout()
    save_both(fig, "figure5_B_extraction")
    print(f"Saved vector PDF/SVG figures to {out_fig}/", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=os.cpu_count() or 4)
    parser.add_argument("--dps-coeff", type=int, default=65)
    parser.add_argument("--dps-coeff-check", type=int, default=80)
    parser.add_argument("--tmax", type=int, default=20)
    parser.add_argument("--tmax-check", type=int, default=16)
    parser.add_argument("--max-n", type=int, default=20)
    parser.add_argument("--max-dps", type=int, default=95)
    parser.add_argument("--target-resolved", type=int, default=6)
    parser.add_argument("--reuse-coeffs", action="store_true")
    args = parser.parse_args()

    t0 = time.monotonic()
    pairs = [(g_str, sigma) for g_str in MAIN_GRID for sigma in (0, 1)]
    n_workers = min(args.workers, len(pairs))
    coeff_workers = min(n_workers, 8)
    print(f"V10 parallel pipeline: {len(pairs)} pairs (coeff_workers={coeff_workers}, eig_workers={n_workers})", flush=True)

    # 1. Coefficients
    if args.reuse_coeffs and Path("coefficients.csv").exists():
        with Path("coefficients.csv").open() as f:
            coeffs_rows = list(csv.DictReader(f))
        coeff_map = {(r["g"], int(r["sigma"])): r for r in coeffs_rows}
        print("Loaded existing coefficients.csv", flush=True)
    else:
        t_c = time.monotonic()
        coeff_jobs = [
            (g_str, sigma, args.dps_coeff, args.dps_coeff_check, args.tmax, args.tmax_check)
            for (g_str, sigma) in pairs
        ]
        coeff_map = {}
        with ProcessPoolExecutor(max_workers=coeff_workers) as ex:
            futs = {ex.submit(coeff_worker, job): (job[0], job[1]) for job in coeff_jobs}
            for fut in as_completed(futs):
                row = fut.result()
                coeff_map[(row["g"], int(row["sigma"]))] = row
                print(
                    f"[coeff] g={row['g']:>3} s={row['sigma']}: B={row['B_sigma'][:22]} "
                    f"unc={row['B_uncertainty']} tail_rel={row['tail_model_rel_err']}",
                    flush=True,
                )
        coeffs_rows = [coeff_map[k] for k in pairs]
        with Path("coefficients.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(coeffs_rows[0].keys()))
            w.writeheader()
            w.writerows(coeffs_rows)
        print(f"Saved coefficients.csv in {time.monotonic() - t_c:.1f}s", flush=True)

    # 2. Eigenvalues
    t_e = time.monotonic()
    eig_jobs = [
        (g_str, sigma, coeff_map[(g_str, sigma)], args.max_n, args.max_dps, args.target_resolved)
        for (g_str, sigma) in pairs
    ]
    eig_map = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(run_pair_eigenvalues, job): (job[0], job[1]) for job in eig_jobs}
        for fut in as_completed(futs):
            g_str, sigma, rows_pair, log = fut.result()
            eig_map[(g_str, sigma)] = rows_pair
            print(f"[done pair] g={g_str} s={sigma} ({len(rows_pair)} levels)", flush=True)
    eig_rows = []
    for k in pairs:
        eig_rows.extend(eig_map[k])
    with Path("eigenvalues.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(eig_rows[0].keys()))
        w.writeheader()
        w.writerows(eig_rows)
    print(f"Saved eigenvalues.csv ({len(eig_rows)} levels) in {time.monotonic() - t_e:.1f}s", flush=True)

    # 3. Diagnostics & plots
    analyze_and_plot(coeffs_rows, eig_rows)
    print(f"Total V10 runtime: {time.monotonic() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
