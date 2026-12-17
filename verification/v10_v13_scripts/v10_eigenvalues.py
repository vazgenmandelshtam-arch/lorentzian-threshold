#!/usr/bin/env python3
"""V10.3 & V10.4: Two independent arbitrary-precision eigenvalue solvers in mpmath
with adaptive precision dps >= max(50, ceil(4*|log10 p0|) + 25), independent
bracketing, node counting, and boundary/matching/precision error budgets.
"""
import argparse
import csv
import math
import time
from pathlib import Path
import mpmath as mp

MAIN_GRID = ["0.5", "1", "1.5", "2", "2.5", "3", "4", "5"]
EXTRA_GRID = ["0.3", "0.35", "10"]
# Extended Bulirsch sequence: higher extrapolation order is essential to reach
# tolerances of 1e-40..1e-48 within reasonable step sizes (the original
# N_SEQ = (2,4,6,8,10,12,16) stalls: a GBS step never converges for H >= 0.18
# when tol < 1e-25, forcing H -> underflow at high dps).
N_SEQ = (2, 4, 6, 8, 10, 12, 16, 24, 32, 48)


def integrator_tol_exp(dps_req, p0_log10_abs):
    """Exponent for the GBS integration tolerance, tied to the depth of the
    level. The V10 5%-resolution criterion needs theta(0) accurate to roughly
    |r| ~ p0^2 * (2A|log p0|+B), i.e. tol ~ 10^-(2|log10 p0| + c); we grant
    a safety margin of ~5 orders and cap at 48 digits (beyond that the cost
    per level grows superlinearly). The working mpmath dps still follows
    dps >= max(50, ceil(4|log10 p0|)+25) as specified."""
    return min(dps_req - 10, max(30, 2 * math.ceil(p0_log10_abs) + 8), 48)


def estimate_level_minutes(dps_req, tol_exp, p0_log10_abs, s_val):
    """Rough wall-clock cost estimate of one level (both methods + checks),
    from the empirically measured GBS scaling:
    H(tol) ~ 10^(-0.0603*tol_exp + 0.77), t_step ~ 0.05 s * (dps/60)^2 at k=9."""
    h_est = mp.mpf(10) ** (-mp.mpf("0.0603") * tol_exp + mp.mpf("0.77"))
    t_turn = float(abs(p0_log10_abs)) * 2.302585093 / 2 + 10 + float(s_val)
    n_steps = t_turn / float(h_est)
    t_step = 0.05 * (dps_req / 60.0) ** 2
    return 12 * 2 * n_steps * t_step / 60.0  # ~12 integrations per method, 2 methods


def gbs_step(rhs, t, y, H, tol):
    """Single Gragg-Bulirsch-Stoer step with polynomial extrapolation in h^2.
    Returns (ok, y_new, k_used, err_last) where err_last is the smallest
    extrapolation error achieved (used for adaptive H control)."""
    dim = len(y)
    T = []
    f0 = rhs(t, y)
    err_last = None
    for k, n in enumerate(N_SEQ):
        h = H / n
        z_prev = list(y)
        z_curr = [y[i] + h * f0[i] for i in range(dim)]
        for m in range(1, n):
            fm = rhs(t + m * h, z_curr)
            z_next = [z_prev[i] + 2 * h * fm[i] for i in range(dim)]
            z_prev, z_curr = z_curr, z_next
        fn = rhs(t + H, z_curr)
        Sn = [(z_curr[i] + z_prev[i] + h * fn[i]) / 2 for i in range(dim)]

        row = [Sn]
        for j in range(1, k + 1):
            ratio2 = mp.mpf(n * n) / mp.mpf(N_SEQ[k - j] * N_SEQ[k - j]) - 1
            prev_row = T[k - 1][j - 1]
            curr_prev = row[j - 1]
            extrap = [curr_prev[i] + (curr_prev[i] - prev_row[i]) / ratio2 for i in range(dim)]
            row.append(extrap)
        T.append(row)

        if k >= 2:
            err = max(
                abs(row[k][i] - row[k - 1][i]) / (1 + abs(row[k][i]))
                for i in range(dim)
            )
            err_last = err
            if err <= tol:
                return True, row[k], k, err
    return False, None, len(N_SEQ), err_last


def gbs_integrate(rhs, t0, t1, y0, tol, max_step, rescale=False):
    """Adaptive GBS integration from t0 to t1. Returns (y_end, sign_changes_y0).

    H is controlled by the measured extrapolation error (empirically
    err ~ H^7.3 near the convergence frontier of the extended N_SEQ), which
    avoids the wasteful failed attempts that a pure halving policy causes
    when tol requires H far below max_step."""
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
        ok, y_new, k_used, err = gbs_step(rhs, t, y, H, tol)
        if not ok:
            # err-adaptive shrink: err ~ H^8 in the worst case; clamp to avoid
            # both under- and overshooting the needed H.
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
        # Growth policy: widen the step as soon as there is a useful error
        # margin; shrink mildly when hugging the convergence frontier.
        if err is not None and err > 0:
            margin = mp.mpf(tol) / err
        else:
            margin = mp.mpf("1e6")
        if margin >= mp.mpf("30"):
            H = direction * min(mp.mpf(max_step), abs(H) * mp.mpf("1.15"))
        elif margin < mp.mpf("5"):
            H = H * mp.mpf("0.85")
    return y, sign_changes


def compute_theta_and_p0(g_str, sigma, n, dps):
    """Compute continuously unwound Ishkhanyan phase theta_sigma(s) and p0."""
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

    p0 = 2 * mp.exp((theta - mp.pi * n) / s)
    return s, theta, p0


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

    def rhs(t, y):
        th = y[0]
        ch = mp.cosh(t)
        sech2 = 1 / (ch * ch)
        Q = s2 + mp.mpf("0.75") * sech2 - p2 * (ch * ch)
        c = mp.cos(th)
        sn = mp.sin(th)
        return [c * c + Q * sn * sn]

    y_end, _ = gbs_integrate(rhs, t_b, mp.mpf(0), [theta_b], tol=tol, max_step=max_step)
    return y_end[0]


def solve_method1(g, s, sigma, n, dps, Y, p_hint=None, tol=None):
    """Independent root finder via globally monotone Prufer phase theta(0, p).

    Two-stage accuracy cascade: a cheap low-precision pass (dps=45,
    tol=1e-22) locates the root to ~1e-21, then the full-precision pass needs
    only a handful of expensive phase integrations to polish it. The root
    tolerance and all final values are still computed at the requested dps
    and tol; only the number of costly integrations is reduced."""
    tol = mp.mpf(tol) if tol is not None else mp.mpf("10") ** (-(dps - 10))
    if tol < mp.mpf("10") ** (-21) and dps > 50:
        _, _, x_coarse = _solve_method1_core(g, s, sigma, n, 45, Y, p_hint,
                                             mp.mpf("10") ** (-22), None, None)
        half = mp.mpf("10") ** (-21)
        return _solve_method1_core(g, s, sigma, n, dps, Y, None, tol,
                                   x_coarse - half, x_coarse + half)[:2]
    return _solve_method1_core(g, s, sigma, n, dps, Y, p_hint, tol, None, None)[:2]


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
            x_lo = x_hi = None  # guess failed to straddle; do a full search
        else:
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

    root_tol = max(mp.mpf("10") ** (-(dps - 12)), tol * mp.mpf(10))
    for _ in range(400):
        if abs(x_hi - x_lo) <= root_tol:
            break
        if f_hi != f_lo:
            x_sec = x_hi - f_hi * (x_hi - x_lo) / (f_hi - f_lo)
            margin = mp.mpf("0.001") * (x_hi - x_lo)
            x_mid = x_sec if (x_lo + margin < x_sec < x_hi - margin) else (x_lo + x_hi) / 2
        else:
            x_mid = (x_lo + x_hi) / 2
        f_mid = F(mp.exp(x_mid))
        if f_mid == 0:
            x_lo = x_hi = x_mid
            break
        if f_mid > 0:
            x_hi, f_hi = x_mid, f_mid
        else:
            x_lo, f_lo = x_mid, f_mid

    x_root = (x_lo + x_hi) / 2
    p_root = mp.exp(x_root)
    th0 = method1_phase_at_origin(p_root, g, s, Y, tol)
    nodes_m1 = int(mp.nint((mp.mpf(1 - sigma) / 2) - th0 / mp.pi))
    return p_root, nodes_m1, x_root


def wkb3_logderiv_u(p, g, u):
    """3-term asymptotic Riccati/WKB logarithmic derivative psi'(u)/psi(u) < 0."""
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

    def rhs(xi, y):
        ex = mp.exp(xi)
        u = ex - 1
        V = g / (1 + u * u)
        return [y[1], y[1] - ex * ex * (V - p2) * y[0]]

    y0_L = [mp.mpf(1), mp.mpf(0)] if sigma == 0 else [mp.mpf(0), mp.mpf(1)]
    y_L, n_L = gbs_integrate(rhs, mp.mpf(0), xi_m, y0_L, tol=tol, max_step=max_step, rescale=True)

    L_xi = (1 + u_b) * wkb3_logderiv_u(p, g, u_b)
    nrm_R = mp.hypot(1, L_xi)
    y0_R = [mp.mpf(1) / nrm_R, L_xi / nrm_R]
    y_R, n_R = gbs_integrate(rhs, xi_b, xi_m, y0_R, tol=tol, max_step=max_step, rescale=True)

    W_norm = (y_L[0] * y_R[1] - y_L[1] * y_R[0]) / (mp.hypot(y_L[0], y_L[1]) * mp.hypot(y_R[0], y_R[1]))
    total_nodes = n_L + n_R
    return W_norm, total_nodes


def method2_outward_nodes(p, g, s, sigma, Y, tol):
    """Independent Sturm node count of psi_L on (0, Y/p) for bracketing Method 2."""
    xi_b = mp.log1p(Y / p)
    p2 = p * p
    max_step = min(mp.mpf("0.2"), mp.pi / (8 * max(s, mp.mpf("0.5"))))

    def rhs(xi, y):
        ex = mp.exp(xi)
        u = ex - 1
        V = g / (1 + u * u)
        return [y[1], y[1] - ex * ex * (V - p2) * y[0]]

    y0_L = [mp.mpf(1), mp.mpf(0)] if sigma == 0 else [mp.mpf(0), mp.mpf(1)]
    _, n_zeros = gbs_integrate(rhs, mp.mpf(0), xi_b, y0_L, tol=tol, max_step=max_step, rescale=True)
    return n_zeros


def solve_method2(g, s, sigma, n, dps, Y, cm=mp.mpf("1.0"), p_seed=None, tol=None):
    """Independent root finder in xi = log(1+u) using Sturm bisection + Wronskian.

    Two-stage accuracy cascade, mirroring Method 1: a coarse Wronskian pass at
    dps=42 locates the root, then the full-precision pass polishes it with a
    handful of expensive integrations."""
    tol = mp.mpf(tol) if tol is not None else mp.mpf("10") ** (-(dps - 10))
    if tol < mp.mpf("10") ** (-21) and dps > 50:
        _, _, x_coarse = _solve_method2_core(g, s, sigma, n, 42, Y, cm, p_seed,
                                             mp.mpf("10") ** (-22), None, None)
        half = mp.mpf("10") ** (-21)
        return _solve_method2_core(g, s, sigma, n, dps, Y, cm, None, tol,
                                  x_coarse - half, x_coarse + half)[:2]
    return _solve_method2_core(g, s, sigma, n, dps, Y, cm, p_seed, tol, None, None)[:2]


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
            # widen the guess a bit before falling back
            for wfac in (2, 10, 100):
                x_lo2, x_hi2 = x_lo - wfac * mp.mpf("10") ** (-21), x_hi + wfac * mp.mpf("10") ** (-21)
                w_lo, _ = method2_wronskian(mp.exp(x_lo2), g, s, sigma, Y, cm, tol)
                w_hi, _ = method2_wronskian(mp.exp(x_hi2), g, s, sigma, Y, cm, tol)
                if (w_lo > 0) != (w_hi > 0):
                    x_lo, x_hi = x_lo2, x_hi2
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
                raise RuntimeError(f"Method 2 failed to bracket Wronskian sign change at g={g}, sigma={sigma}, n={n}")

    root_tol = max(mp.mpf("10") ** (-(dps - 12)), tol * mp.mpf(10))
    for _ in range(400):
        if abs(x_hi - x_lo) <= root_tol:
            break
        if w_hi != w_lo:
            x_sec = x_hi - w_hi * (x_hi - x_lo) / (w_hi - w_lo)
            margin = mp.mpf("0.001") * (x_hi - x_lo)
            x_mid = x_sec if (x_lo + margin < x_sec < x_hi - margin) else (x_lo + x_hi) / 2
        else:
            x_mid = (x_lo + x_hi) / 2
        w_mid, _ = method2_wronskian(mp.exp(x_mid), g, s, sigma, Y, cm, tol)
        if w_mid == 0:
            x_lo = x_hi = x_mid
            break
        if (w_mid > 0) == (w_lo > 0):
            x_lo, w_lo = x_mid, w_mid
        else:
            x_hi, w_hi = x_mid, w_mid

    x_root = (x_lo + x_hi) / 2
    p_root = mp.exp(x_root)
    _, nodes_m2 = method2_wronskian(p_root, g, s, sigma, Y, cm, tol)
    return p_root, nodes_m2, x_root


def run_pair(g_str, sigma, max_n, max_dps, budget_minutes=None):
    """Compute all levels n = 0..max_n for one (g, sigma) pair.

    Runs in an isolated worker process; Methods 1 and 2 remain fully
    independent inside this function (no shared state), and the adaptive
    precision rule dps >= max(50, ceil(4*|log10 p0|)+25) is preserved.
    """
    rows = []
    log = []
    prev_p_m1 = None
    for n in range(0, max_n + 1):
        s_tmp, _, p0_tmp = compute_theta_and_p0(g_str, sigma, n, dps=40)
        if p0_tmp >= mp.sqrt(mp.mpf(g_str)):
            dps_req = 55
            log10_p0 = 0.0
        else:
            log10_p0 = float(mp.log10(abs(p0_tmp)))
            dps_req = max(50, int(math.ceil(4 * abs(log10_p0))) + 25)

        if dps_req > max_dps:
            log.append(f"[SKIP feasibility] g={g_str} sigma={sigma} n={n}: required dps={dps_req} > {max_dps}")
            break

        tol_exp = integrator_tol_exp(dps_req, abs(log10_p0))
        if budget_minutes is not None:
            est_min = estimate_level_minutes(dps_req, tol_exp, abs(log10_p0), float(s_tmp))
            if est_min > budget_minutes:
                log.append(
                    f"[SKIP time-budget] g={g_str} sigma={sigma} n={n}: est {est_min:.0f} min > "
                    f"{budget_minutes} min (dps={dps_req}, tol_int=1e-{tol_exp})"
                )
                break

        Y1 = mp.mpf(max(55, int(math.ceil(0.5 * (dps_req + 10) * math.log(10)))))
        Y2 = Y1 + 4

        s_hi, theta_hi, p0 = compute_theta_and_p0(g_str, sigma, n, dps=dps_req + 10)
        _, _, p0_chk = compute_theta_and_p0(g_str, sigma, n, dps=dps_req + 25)
        p0_err = abs(p0_chk - p0)

        mp.mp.dps = dps_req
        g = mp.mpf(str(g_str))
        s = mp.sqrt(g - mp.mpf("0.25"))
        tol_int = mp.mpf("10") ** (-tol_exp)

        # For n=0 seed the phase solver with the analytic leading value p0
        # (Ishkhanyan formula, independent of Method 2); for n>=1 use the
        # previous level of the same solver shifted by one spectral spacing.
        p_hint = prev_p_m1 * mp.exp(-mp.pi / s) if prev_p_m1 is not None else p0
        p_m1, nodes_m1 = solve_method1(g, s, sigma, n, dps=dps_req, Y=Y1, p_hint=p_hint, tol=tol_int)
        tol_chk = mp.mpf("10") ** (-min(tol_exp + 4, dps_req + 12 - 10))
        p_m1_chk, _ = solve_method1(g, s, sigma, n, dps=dps_req + 12, Y=Y1 + 10, p_hint=p_m1, tol=tol_chk)
        err_m1 = abs(p_m1_chk - p_m1)
        prev_p_m1 = p_m1

        p_m2, nodes_m2 = solve_method2(g, s, sigma, n, dps=dps_req, Y=Y2, cm=mp.mpf("1.0"),
                                      p_seed=p0 if p0 < mp.sqrt(g) else None, tol=tol_int)
        p_m2_chk, _ = solve_method2(g, s, sigma, n, dps=dps_req + 10, Y=Y2 + 10, cm=mp.mpf("0.65"),
                                    p_seed=p_m2, tol=tol_chk)
        err_m2 = abs(p_m2_chk - p_m2)

        diff_methods = abs(p_m1 - p_m2)
        rel_diff_methods = diff_methods / p_m1
        p_err_est = max(err_m1, err_m2, diff_methods)
        regime = "NON_THRESHOLD" if (n == 0 or p0 >= mp.mpf("0.15")) else "THRESHOLD"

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
        log.append(
            f"g={g_str:>4} s={sigma} n={n:2d} [{regime[:5]}] dps={dps_req:3d} tol=1e-{tol_exp} "
            f"p0={mp.nstr(p0,8)} rel_diff={row['rel_diff_methods']} nodes=({nodes_m1},{nodes_m2})"
        )
    return g_str, sigma, rows, log


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-n", type=int, default=20)
    parser.add_argument("--max-dps", type=int, default=140, help="Feasibility ceiling on working dps")
    parser.add_argument("--extra-grid", action="store_true")
    parser.add_argument("--workers", type=int, default=1,
                        help="Parallel worker processes over (g, sigma) pairs; 1 = sequential")
    parser.add_argument("--budget-minutes", type=float, default=None,
                        help="Skip levels whose estimated wall-clock cost exceeds this budget")
    parser.add_argument("--out", type=str, default=None)
    args = parser.parse_args()

    grid = EXTRA_GRID if args.extra_grid else MAIN_GRID
    out_path = Path(args.out) if args.out else Path("eigenvalues_extra.csv" if args.extra_grid else "eigenvalues.csv")

    t_start = time.monotonic()
    pairs = [(g_str, sigma) for g_str in grid for sigma in (0, 1)]

    if args.workers > 1:
        from concurrent.futures import ProcessPoolExecutor

        results = {}
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            from concurrent.futures import as_completed
            futures = {ex.submit(run_pair, g_str, sigma, args.max_n, args.max_dps, args.budget_minutes):
                       (g_str, sigma) for (g_str, sigma) in pairs}
            for fut in as_completed(futures):
                g_str, sigma, rows_pair, log = fut.result()
                results[(g_str, sigma)] = rows_pair
                for line in log:
                    print(line, flush=True)
        rows = []
        for (g_str, sigma) in pairs:
            rows.extend(results[(g_str, sigma)])
    else:
        rows = []
        for (g_str, sigma) in pairs:
            _, _, pair_rows, log = run_pair(g_str, sigma, args.max_n, args.max_dps, args.budget_minutes)
            rows.extend(pair_rows)
            for line in log:
                print(line, flush=True)

    with out_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Saved {out_path} ({len(rows)} levels) in {time.monotonic() - t_start:.1f}s")


if __name__ == "__main__":
    main()
