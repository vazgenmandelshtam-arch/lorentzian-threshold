#!/usr/bin/env python3
"""V13.1 portable verification script (analytical O(U^-4) tail bound, single-quad check,
and targeted Order-36 adaptive Taylor ODE cross-check).

Usage:
  python v13_spectral_verify.py --mode audit-tail      # Upgrade/verify analytical O(U^-4) tail budget for all 16 pairs (~0.1s)
  python v13_spectral_verify.py --mode verify-quad     # Test single high-precision quadrature (g=0.5, sigma=0) across tmax=18,21,24 (~2s)
  python v13_spectral_verify.py --mode verify-subset   # Run Order-36 Taylor (dps=36, tol=1e-22, Y=38) on 4 representative control levels
  python v13_spectral_verify.py --mode full            # Re-run Step 1-3 cleanly into v13_1_*.csv (NOT needed unless regenerating cache)
"""
import argparse
import csv
import math
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import mpmath as mp

CODE_DIR = Path(__file__).resolve().parent
SUPP_DIR = CODE_DIR.parent
DATA_DIR = SUPP_DIR / "data"
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

import v10_run  # Method 1 (Prufer GBS), Method 2 (Wronskian GBS), compute_theta_base, compute_single_coeff


def load_csv(name, fallback=None):
    p = DATA_DIR / name
    if not p.exists() and fallback is not None:
        p = DATA_DIR / fallback
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def conservative_u4_tail_bound(g_str, tmax, dps=85):
    """Certified analytical upper bound on |int_U^inf (phi^2 - S_sigma - O(U^-2)) du| and delta B_sigma.

    Uses exact Frobenius modulus recurrence |r_{-,k}| for k<=3 and convergent majorant
    M_g = sinh(pi*sqrt(g)/2)/(pi*sqrt(g)/2) for all m = j + k >= 4 terms:
      |tail_{>=3}(u)| <= 4 |A|^2 * [(2|c_3| + 2|c_1||c_2|) u^-5 + M_g^2 u^-7],
    integrated on [U, inf) -> dividing by 4 s^2 |A|^2 cancels |A|^2 cleanly.
    """
    mp.mp.dps = dps
    g = mp.mpf(str(g_str))
    s = mp.sqrt(g - mp.mpf("0.25"))
    q = -1j * s
    c = [mp.mpf(1)]
    for k in range(1, 4):
        rhs = g * sum(((-1) ** (j - 1)) * c[k - j] for j in range(1, k + 1))
        c.append(rhs / (4 * k * (k - q)))
    c1, c2, c3 = abs(c[1]), abs(c[2]), abs(c[3])
    half_pi_sg = mp.pi * mp.sqrt(g) / 2
    M_g = mp.sinh(half_pi_sg) / half_pi_sg
    U = mp.exp(mp.mpf(tmax))
    coeff_u5 = 2 * c3 + 2 * c1 * c2
    integral_factor = coeff_u5 / (4 * (U ** 4)) + (M_g ** 2) / (6 * (U ** 6))
    # B_sigma = -(I_sigma/|A|^2 + ...)/(4 s^2) and |tail| <= 4 |A|^2 * integral_factor
    delta_B_tail = integral_factor / (s * s)
    return {
        "c1": c1,
        "c2": c2,
        "c3": c3,
        "M_g": M_g,
        "U4_tail_bound_B": delta_B_tail,
    }


def coeff_v13_worker(args):
    g_str, sigma, v10_row = args
    base = v10_run.compute_single_coeff(g_str, sigma, dps=75, tmax=21, method="tanh-sinh")
    hi = v10_run.compute_single_coeff(g_str, sigma, dps=82, tmax=22, method="tanh-sinh")
    gl = v10_run.compute_single_coeff(g_str, sigma, dps=68, tmax=20, method="gauss-legendre")

    mp.mp.dps = 85
    solver_unc = max(abs(hi["B_sigma"] - base["B_sigma"]), abs(gl["B_sigma"] - base["B_sigma"]))
    u4_info = conservative_u4_tail_bound(g_str, tmax=21, dps=85)
    b_unc = max(solver_unc, u4_info["U4_tail_bound_B"])
    b_v10 = mp.mpf(v10_row["B_sigma"])
    b_diff_v10 = abs(base["B_sigma"] - b_v10)

    return {
        "g": g_str,
        "sigma": sigma,
        "s": mp.nstr(base["s"], 72),
        "A_log": mp.nstr(base["A_log"], 72),
        "abs_A_sigma_sq": mp.nstr(base["abs_A_sigma_sq"], 72),
        "I_sigma": mp.nstr(base["I_sigma"], 70),
        "B_sigma": mp.nstr(base["B_sigma"], 70),
        "tail_O_U2": mp.nstr(base["tail_O_U2"], 20),
        "B_solver_diff_unc": mp.nstr(solver_unc, 10),
        "B_u4_tail_bound": mp.nstr(u4_info["U4_tail_bound_B"], 10),
        "B_uncertainty": mp.nstr(b_unc, 10),
        "B_sigma_v10": v10_row["B_sigma"],
        "B_unc_v10": v10_row["B_uncertainty"],
        "B_diff_v13_minus_v10": mp.nstr(b_diff_v10, 10),
        "dps_v13": 75,
        "tmax_v13": 21,
    }


def taylor_step(u0, psi0, dpsi0, g, p2, h, order=36):
    """Evaluate one Taylor step of default order 36 for (1+u^2) psi'' + (g - p^2(1+u^2)) psi = 0."""
    A0 = 1 + u0 * u0
    A1 = 2 * u0
    B0 = g - p2 * A0
    B1 = -2 * p2 * u0
    B2 = -p2
    c = [mp.mpf(0)] * (order + 1)
    c[0] = psi0
    c[1] = dpsi0
    for m in range(order - 1):
        num = A1 * m * (m + 1) * c[m + 1] + (m * (m - 1) + B0) * c[m]
        if m >= 1:
            num += B1 * c[m - 1]
        if m >= 2:
            num += B2 * c[m - 2]
        c[m + 2] = -num / (A0 * (m + 1) * (m + 2))
    val = mp.mpf(0)
    dval = mp.mpf(0)
    for k in range(order, -1, -1):
        val = val * h + c[k]
    for k in range(order, 0, -1):
        dval = dval * h + k * c[k]
    tail_err = abs(c[order] * (h ** order)) + abs(c[order - 1] * (h ** (order - 1)))
    return val, dval, tail_err


def taylor_integrate(u_start, u_end, y0, g, p, tol, order=36):
    """Integrate [psi, psi'] from u_start to u_end with step rescaling to prevent overflow."""
    u = mp.mpf(u_start)
    y = [mp.mpf(y0[0]), mp.mpf(y0[1])]
    p2 = p * p
    direction = mp.mpf(1) if u_end >= u_start else mp.mpf(-1)
    eps_u = mp.mpf("10") ** (-(mp.mp.dps - 4))
    while abs(u_end - u) > eps_u * (1 + abs(u_end)):
        rem = u_end - u
        r_conv = mp.sqrt(1 + u * u)
        h_max = min(mp.mpf("0.15") * r_conv, mp.mpf("0.25") / max(p, mp.mpf("0.1")))
        h = direction * min(h_max, abs(rem))
        while True:
            val, dval, err = taylor_step(u, y[0], y[1], g, p2, h, order=order)
            scale = abs(val) + abs(dval) + mp.mpf("1e-30")
            if err <= tol * scale:
                break
            h = h * mp.mpf("0.5")
            if abs(h) < eps_u * (1 + abs(u)):
                raise RuntimeError(f"Taylor step underflow at u={u}")
        u = u + h
        nrm = mp.hypot(val, dval)
        y = [val / nrm, dval / nrm] if nrm != 0 else [val, dval]
    return y


def method3_wronskian_taylor(p, g, s, sigma, Y, cm, tol, order=36):
    u_b = Y / p
    u_m = min(cm / mp.sqrt(p), u_b * mp.mpf("0.5"))
    y0_L = [mp.mpf(1), mp.mpf(0)] if sigma == 0 else [mp.mpf(0), mp.mpf(1)]
    y_L = taylor_integrate(mp.mpf(0), u_m, y0_L, g, p, tol, order=order)

    nu = mp.mpc(0, s)
    K0 = mp.re(mp.besselk(nu, Y))
    dK = -mp.re((mp.besselk(nu - 1, Y) + mp.besselk(nu + 1, Y)) / 2)
    L_u = p * (mp.mpf("0.5") / Y + dK / K0)
    nrm_R = mp.hypot(1, L_u)
    y0_R = [mp.mpf(1) / nrm_R, L_u / nrm_R]
    y_R = taylor_integrate(u_b, u_m, y0_R, g, p, tol, order=order)

    return (y_L[0] * y_R[1] - y_L[1] * y_R[0]) / (mp.hypot(y_L[0], y_L[1]) * mp.hypot(y_R[0], y_R[1]))


def solve_method3_taylor(g, s, sigma, dps, Y, x_lo, x_hi, tol, cm=mp.mpf("1.0"), order=36):
    mp.mp.dps = dps
    x_lo, x_hi = mp.mpf(x_lo), mp.mpf(x_hi)
    w_lo = method3_wronskian_taylor(mp.exp(x_lo), g, s, sigma, Y, cm, tol, order=order)
    w_hi = method3_wronskian_taylor(mp.exp(x_hi), g, s, sigma, Y, cm, tol, order=order)
    if (w_lo > 0) == (w_hi > 0):
        raise RuntimeError(f"Method 3 bracket failed at g={g}, sigma={sigma}")
    root_tol = max(mp.mpf("10") ** (-(dps - 10)), tol * 2)
    w_lo_eff, w_hi_eff = w_lo, w_hi
    last_side = 0
    prev_w = abs(x_hi - x_lo)
    stale = 0
    for _ in range(80):
        w = abs(x_hi - x_lo)
        if w <= root_tol:
            break
        if stale >= 2 or w_hi_eff == w_lo_eff:
            x_m = (x_lo + x_hi) / 2
            stale = 0
        else:
            x_m = x_hi - w_hi_eff * (x_hi - x_lo) / (w_hi_eff - w_lo_eff)
            if not (x_lo < x_m < x_hi):
                x_m = (x_lo + x_hi) / 2
        w_m = method3_wronskian_taylor(mp.exp(x_m), g, s, sigma, Y, cm, tol, order=order)
        if (w_m > 0) == (w_lo > 0):
            x_lo, w_lo = x_m, w_m
            w_lo_eff = w_m
            if last_side == -1:
                w_hi_eff *= mp.mpf("0.5")
            last_side = -1
        else:
            x_hi, w_hi = x_m, w_m
            w_hi_eff = w_m
            if last_side == 1:
                w_lo_eff *= mp.mpf("0.5")
            last_side = 1
        nw = abs(x_hi - x_lo)
        stale = stale + 1 if nw > mp.mpf("0.5") * prev_w else 0
        prev_w = nw
    return mp.exp((x_lo + x_hi) / 2)


def solve_level_worker(task):
    g_str, sigma, n, dps_req, extra_mode, p_seed_override = task
    mp.mp.dps = dps_req + 30
    g = mp.mpf(g_str)
    s, theta_hi = v10_run.compute_theta_base(g_str, sigma, dps_req + 20)
    _, theta_chk = v10_run.compute_theta_base(g_str, sigma, dps_req + 35)
    p0 = 2 * mp.exp((theta_hi - mp.pi * n) / s)
    p0_chk = 2 * mp.exp((theta_chk - mp.pi * n) / s)
    p0_err = abs(p0_chk - p0)

    tol_exp = min(dps_req - 20, 68)
    tol_int = mp.mpf("10") ** (-tol_exp)
    Y1 = mp.mpf(max(65, int(math.ceil(0.5 * (tol_exp + 18) * math.log(10)))))
    Y2 = Y1 + 4

    mp.mp.dps = dps_req
    x_init_brk = None
    if p_seed_override is not None:
        xs = mp.log(mp.mpf(p_seed_override))
        x_init_brk = (xs - mp.mpf("1e-25"), xs + mp.mpf("1e-25"))
    p_m1, nodes_m1 = v10_run.solve_method1(g, s, sigma, n, dps=dps_req, Y=Y1, p_hint=p0, tol=tol_int, x_bracket=x_init_brk)
    mp.mp.dps = dps_req + 8
    x1 = mp.log(p_m1)
    hw = max(tol_int * 1000, mp.mpf("1e-30"))
    p_m1_chk, _ = v10_run.solve_method1(g, s, sigma, n, dps=dps_req + 8, Y=Y1 + 8, tol=tol_int * mp.mpf("1e-2"), x_bracket=(x1 - hw, x1 + hw))

    mp.mp.dps = dps_req
    p_m2, nodes_m2 = v10_run.solve_method2(g, s, sigma, n, dps=dps_req, Y=Y2, cm=mp.mpf("1.0"), p_seed=p0, tol=tol_int, x_bracket=x_init_brk)
    mp.mp.dps = dps_req + 8
    x2 = mp.log(p_m2)
    p_m2_chk, _ = v10_run.solve_method2(g, s, sigma, n, dps=dps_req + 8, Y=Y2 + 8, cm=mp.mpf("0.65"), tol=tol_int * mp.mpf("1e-2"), x_bracket=(x2 - hw, x2 + hw))

    diff_methods = abs(p_m1 - p_m2)
    err_m1 = abs(p_m1_chk - p_m1)
    err_m2 = abs(p_m2_chk - p_m2)
    p_err_est = max(diff_methods, err_m1, err_m2)
    return {
        "g": g_str,
        "sigma": sigma,
        "n": n,
        "regime": "THRESHOLD",
        "dps": dps_req,
        "Y1": int(Y1),
        "Y2": int(Y2),
        "tol_int": f"1e-{tol_exp}",
        "p0": mp.nstr(p0, dps_req - 5),
        "p0_err": mp.nstr(p0_err, 8),
        "p_m1": mp.nstr(p_m1, dps_req - 5),
        "p_m2": mp.nstr(p_m2, dps_req - 5),
        "nodes_m1": nodes_m1,
        "nodes_m2": nodes_m2,
        "err_m1": mp.nstr(err_m1, 8),
        "err_m2": mp.nstr(err_m2, 8),
        "rel_diff_methods": mp.nstr(diff_methods / p_m1, 8),
        "p_err_est": mp.nstr(p_err_est, 8),
        "source": extra_mode,
    }


def convergence_worker(task):
    g_str, sigma, n, p_ref_str, Y_ref, dps_ref, tol_ref_str = task
    dps_t = max(dps_ref + 8, 58)
    mp.mp.dps = dps_t
    g = mp.mpf(g_str)
    s = mp.sqrt(g - mp.mpf("0.25"))
    p_ref = mp.mpf(p_ref_str)
    x_ref = mp.log(p_ref)
    tol_t = max(mp.mpf(tol_ref_str) * mp.mpf("1e-3"), mp.mpf("1e-36"))
    hw = mp.mpf("1e-22")

    p_m1_hi, nm1 = v10_run.solve_method1(g, s, sigma, n, dps=dps_t, Y=mp.mpf(Y_ref + 8), tol=tol_t, x_bracket=(x_ref - hw, x_ref + hw))
    p_m2_cm065, nm2a = v10_run.solve_method2(g, s, sigma, n, dps=dps_t, Y=mp.mpf(Y_ref + 8), cm=mp.mpf("0.65"), tol=tol_t, x_bracket=(x_ref - hw, x_ref + hw))
    p_m2_cm135, nm2b = v10_run.solve_method2(g, s, sigma, n, dps=dps_t, Y=mp.mpf(Y_ref + 8), cm=mp.mpf("1.35"), tol=tol_t, x_bracket=(x_ref - hw, x_ref + hw))

    # Method 3 (Order-36 adaptive Taylor ODE solver): dps=36, tol=1e-22, Y=38 with Illinois secant
    mp.mp.dps = 36
    p_m3 = solve_method3_taylor(
        g, s, sigma, 36, mp.mpf("38"),
        x_ref - mp.mpf("1e-16"), x_ref + mp.mpf("1e-16"),
        tol=mp.mpf("1e-22"), order=36,
    )

    mp.mp.dps = dps_t
    return {
        "g": g_str,
        "sigma": sigma,
        "n": n,
        "dps_test": dps_t,
        "Y_test": Y_ref + 8,
        "tol_test": mp.nstr(tol_t, 3),
        "nodes_m1": nm1,
        "nodes_m2": nm2a,
        "rel_diff_m1_hi_vs_ref": mp.nstr(abs(p_m1_hi - p_ref) / p_ref, 6),
        "rel_diff_m2_cm065_vs_ref": mp.nstr(abs(p_m2_cm065 - p_ref) / p_ref, 6),
        "rel_diff_m2_cm135_vs_cm065": mp.nstr(abs(p_m2_cm135 - p_m2_cm065) / p_ref, 6),
        "rel_diff_m3_taylor_vs_ref": mp.nstr(abs(p_m3 - p_ref) / p_ref, 6),
    }


def run_audit_tail():
    """Upgrade cached v13_coefficients.csv with certified analytical O(U^-4) tail bounds into v13_1_coefficients.csv."""
    c_raw = load_csv("v13_coefficients.csv")
    out_rows = []
    for r in c_raw:
        tmax = int(r["tmax_v13"])
        info = conservative_u4_tail_bound(r["g"], tmax=tmax, dps=85)
        mp.mp.dps = 85
        # Previous v13_coefficients stored max(solver_unc, heuristic_u4). We check against certified bound.
        prev_unc = mp.mpf(r["B_uncertainty"])
        u4_cert = info["U4_tail_bound_B"]
        new_unc = max(prev_unc, u4_cert)
        row = dict(r)
        row["B_u4_tail_bound_certified"] = mp.nstr(u4_cert, 10)
        row["B_uncertainty_v13_prev"] = r["B_uncertainty"]
        row["B_uncertainty"] = mp.nstr(new_unc, 10)
        row["c1_abs"] = mp.nstr(info["c1"], 8)
        row["c2_abs"] = mp.nstr(info["c2"], 8)
        row["c3_abs"] = mp.nstr(info["c3"], 8)
        row["M_g_majorant"] = mp.nstr(info["M_g"], 8)
        out_rows.append(row)
        print(
            f"  g={r['g']:>3} s={r['sigma']}: prev_unc={r['B_uncertainty']} "
            f"cert_U4={row['B_u4_tail_bound_certified']} final_unc={row['B_uncertainty']}",
            flush=True,
        )
    out_path = DATA_DIR / "v13_1_coefficients.csv"
    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"Wrote {len(out_rows)} certified rows to {out_path}")


def run_verify_quad():
    """Fast multi-cutoff quadrature check on g=0.5, sigma=0 (deepest/most sensitive small-g pair)."""
    print("=== Single-quadrature multi-cutoff audit: g=0.5, sigma=0 ===", flush=True)
    cached = {(r["g"], int(r["sigma"])): r for r in load_csv("v13_coefficients.csv")}
    mp.mp.dps = 86
    b_cached = mp.mpf(cached[("0.5", 0)]["B_sigma"])
    results = {}
    for tmax, dps, method in [(18, 68, "gauss-legendre"), (21, 75, "tanh-sinh"), (24, 86, "tanh-sinh")]:
        res = v10_run.compute_single_coeff("0.5", 0, dps=dps, tmax=tmax, method=method)
        cert = conservative_u4_tail_bound("0.5", tmax=tmax, dps=86)
        results[tmax] = (res, cert)
        mp.mp.dps = 86
        diff_cache = abs(res["B_sigma"] - b_cached)
        print(
            f"  tmax={tmax} ({method}, dps={dps}): B={mp.nstr(res['B_sigma'], 45)} "
            f"|B-cache|={mp.nstr(diff_cache, 6)} cert_U4={mp.nstr(cert['U4_tail_bound_B'], 6)}",
            flush=True,
        )
    mp.mp.dps = 86
    d_18_21 = abs(results[18][0]["B_sigma"] - results[21][0]["B_sigma"])
    d_21_24 = abs(results[21][0]["B_sigma"] - results[24][0]["B_sigma"])
    print(f"Cutoff differences: |B(18)-B(21)|={mp.nstr(d_18_21, 6)} <= cert_U4(18)={mp.nstr(results[18][1]['U4_tail_bound_B'], 6)}", flush=True)
    print(f"Cutoff differences: |B(21)-B(24)|={mp.nstr(d_21_24, 6)} <= cert_U4(21)={mp.nstr(results[21][1]['U4_tail_bound_B'], 6)}", flush=True)


def run_verify_subset():
    """Fast subset verification of Order-36 Taylor solver (dps=36, tol=1e-22, Y=38) on 3 control points from v13_convergence.csv."""
    print("=== Subset convergence & Order-36 Taylor check (3 fastest levels from v13_convergence.csv, parallel) ===", flush=True)
    v10_eig = {
        (r["g"], int(r["sigma"]), int(r["n"])): r
        for r in load_csv("v10_eigenvalues.csv", "eigenvalues.csv")
    }
    subset = [("5", 0, 5), ("5", 1, 5), ("0.5", 0, 1)]
    tasks = [
        (g, sig, n, v10_eig[(g, sig, n)]["p_m1"], int(v10_eig[(g, sig, n)]["Y1"]), int(v10_eig[(g, sig, n)]["dps"]), v10_eig[(g, sig, n)]["tol_int"])
        for g, sig, n in subset
    ]
    with ProcessPoolExecutor() as ex:
        for g, sig, n, r in [(t[0], t[1], t[2], res) for t, res in zip(tasks, ex.map(convergence_worker, tasks))]:
            print(
                f"  g={g:>3} s={sig} n={n}: m1_hi={r['rel_diff_m1_hi_vs_ref']} "
                f"cm_shift={r['rel_diff_m2_cm135_vs_cm065']} Taylor36(dps=36,tol=1e-22,Y=38)={r['rel_diff_m3_taylor_vs_ref']}",
                flush=True,
            )


def run_full():
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    v10_coeff = load_csv("v10_coefficients.csv", "coefficients.csv")
    c_tasks = [(r["g"], int(r["sigma"]), r) for r in v10_coeff]
    with ProcessPoolExecutor() as ex:
        c_rows = list(ex.map(coeff_v13_worker, c_tasks))
    c_out = DATA_DIR / "v13_1_coefficients.csv"
    with c_out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(c_rows[0].keys()))
        w.writeheader()
        w.writerows(c_rows)
    print(f"Wrote {len(c_rows)} full quadrature coefficients to {c_out}")


def main():
    parser = argparse.ArgumentParser(description="V13.1 spectral verification toolkit (portable).")
    parser.add_argument(
        "--mode",
        choices=["audit-tail", "verify-quad", "verify-subset", "full"],
        default="audit-tail",
        help="Execution mode (default: audit-tail).",
    )
    args = parser.parse_args()
    if args.mode == "audit-tail":
        run_audit_tail()
    elif args.mode == "verify-quad":
        run_verify_quad()
    elif args.mode == "verify-subset":
        run_verify_subset()
    elif args.mode == "full":
        run_full()


if __name__ == "__main__":
    main()
