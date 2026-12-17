#!/usr/bin/env python3
"""V10.2: High-precision computation of I_sigma(g), |A_sigma|^2, and B_sigma(g)
without any spectral fitting. Varies working precision (dps), upper cutoff
(tmax = log U), and quadrature rule (tanh-sinh vs gauss-legendre), and verifies
the analytic O(U^{-2}) tail contribution.
"""
import argparse
import csv
import time
from pathlib import Path
import mpmath as mp

MAIN_GRID = ["0.5", "1", "1.5", "2", "2.5", "3", "4", "5"]
EXTRA_GRID = ["0.3", "0.35", "10"]


def compute_single(g_str, sigma, dps=70, tmax=20, method="tanh-sinh"):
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

    # Analytic O(U^{-2}) leading tail integral from U = exp(tmax) to infinity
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
        outer=outer,
        Kdiff=Kdiff,
        dps=dps,
        tmax=tmax,
        method=method,
    )


def evaluate_with_error_budget(g_str, sigma, dps_base=75, tmax_base=22):
    base = compute_single(g_str, sigma, dps=dps_base, tmax=tmax_base, method="tanh-sinh")
    hi_dps = compute_single(g_str, sigma, dps=dps_base + 20, tmax=tmax_base, method="tanh-sinh")
    lo_cut = compute_single(g_str, sigma, dps=dps_base, tmax=tmax_base - 4, method="tanh-sinh")
    gl_run = compute_single(g_str, sigma, dps=dps_base, tmax=tmax_base, method="gauss-legendre")

    mp.mp.dps = dps_base + 20
    diff_dps = abs(hi_dps["B_sigma"] - base["B_sigma"])
    diff_gl = abs(gl_run["B_sigma"] - base["B_sigma"])
    diff_cut_corr = abs(base["B_sigma"] - lo_cut["B_sigma"])
    raw_shift = base["I_raw"] - lo_cut["I_raw"]
    pred_shift = lo_cut["tail_O_U2"] - base["tail_O_U2"]
    tail_model_rel_err = abs(raw_shift - pred_shift) / abs(pred_shift) if pred_shift != 0 else mp.mpf("0")

    B_unc = max(diff_dps, diff_gl, diff_cut_corr, mp.mpf("10") ** (-dps_base + 25))
    return dict(
        g=g_str,
        sigma=sigma,
        s=mp.nstr(hi_dps["s"], 45),
        A_log=mp.nstr(hi_dps["A_log"], 45),
        abs_A_sigma_sq=mp.nstr(hi_dps["abs_A_sigma_sq"], 45),
        I_sigma=mp.nstr(hi_dps["I_sigma"], 45),
        B_sigma=mp.nstr(hi_dps["B_sigma"], 45),
        B_raw_tmax=mp.nstr(hi_dps["B_raw"], 45),
        tail_O_U2=mp.nstr(hi_dps["tail_O_U2"], 12),
        tail_model_rel_err=mp.nstr(tail_model_rel_err, 8),
        diff_dps=mp.nstr(diff_dps, 8),
        diff_gl=mp.nstr(diff_gl, 8),
        diff_cut_corr=mp.nstr(diff_cut_corr, 8),
        B_uncertainty=mp.nstr(B_unc, 8),
        dps_base=dps_base,
        dps_check=dps_base + 20,
        tmax=tmax_base,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dps", type=int, default=75)
    parser.add_argument("--tmax", type=int, default=22)
    parser.add_argument("--extra-grid", action="store_true")
    parser.add_argument("--out", type=str, default=None)
    args = parser.parse_args()

    grid = EXTRA_GRID if args.extra_grid else MAIN_GRID
    out_path = Path(args.out) if args.out else Path("coefficients_extra.csv" if args.extra_grid else "coefficients.csv")

    t0 = time.monotonic()
    rows = []
    for g_str in grid:
        for sigma in (0, 1):
            row = evaluate_with_error_budget(g_str, sigma, dps_base=args.dps, tmax_base=args.tmax)
            rows.append(row)
            print(
                f"g={g_str:>4} sigma={sigma}: B={row['B_sigma'][:22]} "
                f"unc={row['B_uncertainty']} tail_rel={row['tail_model_rel_err']}",
                flush=True,
            )

    with out_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Saved {out_path} in {time.monotonic() - t0:.1f}s")


if __name__ == "__main__":
    main()
