#!/usr/bin/env python3
"""V13.1 portable near-critical sweep s -> 0+ (g = 1/4 + s^2) for both parities.

Evaluates on u = exp(t) in [0, tmax] with analytic O(U^-2) tail correction,
cross-checked between (tmax=14, gauss-legendre, dps) and (tmax=16, tanh-sinh, dps+15).

Usage:
  python near_critical_check.py --verify-one    # Fast 1-point check against cached data/near_critical.csv
  python near_critical_check.py --full          # Regenerate data/v13_1_near_critical.csv (preserves near_critical.csv)
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import mpmath as mp

CODE_DIR = Path(__file__).resolve().parent
DATA_DIR = CODE_DIR.parent / "data"


def compute_near_crit_single(s_str, sigma, dps, tmax, method):
    mp.mp.dps = dps
    s = mp.mpf(s_str)
    g = mp.mpf("0.25") + s * s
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
        return mp.re(
            2 * mp.re(A_conn * A_conn * mp.power(u, 1 - 2j * s) * (1 + 2 * a_m / (u * u)))
            + 2 * norm_A2 * (u + (a_m + a_p) / u)
        )

    Pi_1 = mp.re(2 * mp.re(A_conn * A_conn * (1 / (2 - 2j * s) + 2 * a_m / (-2j * s))) + norm_A2)

    qkw = dict(method=method)
    p01 = mp.quad(lambda u: phi(u) ** 2, [0, mp.mpf("0.5"), 1], **qkw)
    ptail_num = mp.fsum(
        mp.quad(lambda t: mp.exp(t) * (phi(mp.exp(t)) ** 2 - S_sub(mp.exp(t))), [k, k + 1], **qkw)
        for k in range(tmax)
    )
    U = mp.exp(tmax)
    tail_O_U2 = mp.re(
        2 * mp.re(A_conn * A_conn * (a_m * a_m + 2 * d_m) * mp.power(U, -2 - 2j * s) / (2 + 2j * s))
        + norm_A2 * (mp.re(a_m * a_p) + 2 * mp.re(d_m)) * mp.power(U, -2)
    )
    ptail = ptail_num + tail_O_U2
    I_sigma = p01 - Pi_1 + ptail

    ratio = I_sigma / norm_A2
    limit_val = mp.mpf("0.75") * mp.log(2) - mp.mpf("0.375") + ((-1) ** (sigma + 1)) * mp.pi / 8
    diff_limit = ratio - limit_val

    A_log = g / (4 * s * s * (1 + s * s))
    A_rem = A_log - mp.mpf(1) / (16 * s * s)
    re_digamma = mp.re(mp.digamma(-1 + 1j * s))
    outer = g / (1 + s * s) * (mp.log(2) - mp.mpf("0.5") + re_digamma)
    Kdiff = -g / (1 + s * s) ** 2
    B_sigma = -(ratio + outer + Kdiff) / (4 * s * s)

    return dict(
        s=s, g=g, norm_A2=norm_A2, p01=p01, Pi_1=Pi_1, ptail=ptail,
        I_sigma=I_sigma, ratio=ratio, limit_val=limit_val, diff_limit=diff_limit,
        A_log=A_log, A_rem=A_rem, re_digamma=re_digamma, B_sigma=B_sigma,
    )


def _worker(task):
    s_str, sigma = task
    dps = 45 if float(s_str) >= 0.01 else 60
    base = compute_near_crit_single(s_str, sigma, dps=dps, tmax=14, method="gauss-legendre")
    chk = compute_near_crit_single(s_str, sigma, dps=dps + 15, tmax=16, method="tanh-sinh")
    quad_unc = abs(base["ratio"] - chk["ratio"])
    B_unc = abs(base["B_sigma"] - chk["B_sigma"])
    s = base["s"]
    return {
        "s": s_str,
        "g": mp.nstr(base["g"], 30),
        "sigma": sigma,
        "abs_A_sq": mp.nstr(base["norm_A2"], 25),
        "p01_over_A2": mp.nstr(base["p01"] / base["norm_A2"], 20),
        "minus_Pi1_over_A2": mp.nstr(-base["Pi_1"] / base["norm_A2"], 25),
        "tail_over_A2": mp.nstr(base["ptail"] / base["norm_A2"], 20),
        "I_over_A2": mp.nstr(base["ratio"], 25),
        "limit_exact": mp.nstr(base["limit_val"], 25),
        "diff_to_limit": mp.nstr(base["diff_limit"], 12),
        "diff_over_s2": mp.nstr(base["diff_limit"] / (s * s), 12),
        "quad_unc_ratio": mp.nstr(quad_unc, 6),
        "A_log": mp.nstr(base["A_log"], 25),
        "A_minus_1_over_16s2": mp.nstr(base["A_rem"], 15),
        "re_digamma_m1_is": mp.nstr(base["re_digamma"], 20),
        "B_sigma": mp.nstr(base["B_sigma"], 25),
        "B_unc": mp.nstr(B_unc, 6),
        "s2_times_B_sigma": mp.nstr(s * s * base["B_sigma"], 15),
    }


def verify_one():
    cached_path = DATA_DIR / "near_critical.csv"
    with cached_path.open(encoding="utf-8") as f:
        cached = {(r["s"], int(r["sigma"])): r for r in csv.DictReader(f)}
    row = _worker(("0.0125", 0))
    c = cached[("0.0125", 0)]
    mp.mp.dps = 45
    diff_ratio = abs(mp.mpf(row["I_over_A2"]) - mp.mpf(c["I_over_A2"]))
    diff_B = abs(mp.mpf(row["B_sigma"]) - mp.mpf(c["B_sigma"]))
    print(f"Near-critical single-point verify (s=0.0125, sigma=0):")
    print(f"  computed I/|A|^2={row['I_over_A2']} s^2*B={row['s2_times_B_sigma']} unc={row['quad_unc_ratio']}")
    print(f"  |computed - cached| in I/|A|^2 = {mp.nstr(diff_ratio, 6)}; in B = {mp.nstr(diff_B, 6)}")


def run_full():
    s_grid = ["0.2", "0.1", "0.05", "0.025", "0.0125", "0.005", "0.001", "1e-4", "1e-5"]
    out_path = DATA_DIR / "v13_1_near_critical.csv"
    tasks = [(s_str, sigma) for s_str in s_grid for sigma in (0, 1)]
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(_worker, tasks))
    for row in rows:
        print(
            f"s={row['s']:>6} sig={row['sigma']}: I/|A|^2={row['I_over_A2'][:15]} "
            f"diff={row['diff_to_limit']} diff/s^2={row['diff_over_s2']} "
            f"s^2*B={row['s2_times_B_sigma']} unc={row['quad_unc_ratio']}",
            flush=True,
        )
    with out_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {out_path}")


def main():
    parser = argparse.ArgumentParser(description="V13.1 portable near-critical verification.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--verify-one", action="store_true", help="Check one point against cached near_critical.csv.")
    group.add_argument("--full", action="store_true", help="Recompute full grid into v13_1_near_critical.csv.")
    args = parser.parse_args()
    if args.full:
        run_full()
    else:
        verify_one()


if __name__ == "__main__":
    main()
