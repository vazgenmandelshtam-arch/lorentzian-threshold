#!/usr/bin/env python3
"""V13.1 portable full-precision diagnostics and itemized uncertainty propagation.

Reads full-precision strings from:
  - data/v10_eigenvalues.csv (V10 baseline; fallback eigenvalues.csv)
  - data/v13_extra_eigenvalues.csv (V13 re-resolved & deeper levels)
  - data/v13_1_coefficients.csv (certified V13.1 O(U^-4) tail bounds; fallback v13_coefficients.csv)

Preserves all raw input CSVs untouched and writes:
  - data/v13_1_residuals.csv (all 126 raw rows at full precision)
  - data/v13_1_residuals_latest.csv (deduplicated 123 unique (g, sigma, n) levels)
"""
import argparse
import csv
from pathlib import Path
import mpmath as mp

CODE_DIR = Path(__file__).resolve().parent
DATA_DIR = CODE_DIR.parent / "data"


def load_rows():
    v10_path = DATA_DIR / "v10_eigenvalues.csv"
    if not v10_path.exists():
        v10_path = DATA_DIR / "eigenvalues.csv"
    with v10_path.open(encoding="utf-8") as f:
        v10 = list(csv.DictReader(f))
    for r in v10:
        r["source"] = "V10"

    extra_path = DATA_DIR / "v13_extra_eigenvalues.csv"
    v13 = []
    if extra_path.exists():
        with extra_path.open(encoding="utf-8") as f:
            v13 = list(csv.DictReader(f))
    return v10 + v13


def analyze_row(row, coeff_map):
    g_str = row["g"]
    sigma = int(row["sigma"])
    n = int(row["n"])
    dps = int(row["dps"])
    mp.mp.dps = max(dps + 40, 130)

    c = coeff_map[(g_str, sigma)]
    g = mp.mpf(g_str)
    s = mp.sqrt(g - mp.mpf("0.25"))
    A = g / (4 * s * s * (1 + s * s))
    A_unc = abs(A) * mp.mpf("1e-115")  # exact closed form evaluated at dps>=130
    B = mp.mpf(c["B_sigma"])
    B_unc = mp.mpf(c["B_uncertainty"])

    p0 = mp.mpf(row["p0"])
    p0_err = max(mp.mpf(row["p0_err"]), p0 * (mp.mpf(10) ** (-(dps - 12))))
    p = mp.mpf(row["p_m1"])
    p_err = max(mp.mpf(row["p_err_est"]), p * (mp.mpf(10) ** (-(dps - 12))))

    L = mp.log(p)
    L0 = mp.log(p0)
    absL = abs(L)
    absL0 = abs(L0)
    two_A2 = 2 * A * A

    log_ratio = mp.log(p / p0)
    R_p = log_ratio - A * p * p * L - B * p * p
    R_0 = log_ratio - A * p0 * p0 * L0 - B * p0 * p0

    denom_p4L2 = (p ** 4) * (L ** 2)
    denom_04L2 = (p0 ** 4) * (L0 ** 2)
    Q_p = R_p / denom_p4L2
    Q_0 = R_0 / denom_04L2
    Q_diff = Q_0 - two_A2

    denom_Tp = (p ** 4) * (1 + absL)
    denom_T0 = (p0 ** 4) * (1 + absL0)
    T_p_diag = R_p / denom_Tp
    R0_sub = R_0 - two_A2 * (p0 ** 4) * (L0 ** 2)
    T_0_diag = R0_sub / denom_T0

    # Itemized error contributions in log-phase remainders
    err_log = p_err / p + p0_err / p0
    err_p_model = abs(2 * A * p * L + A * p + 2 * B * p) * p_err
    err_p0_model = abs(2 * A * p0 * L0 + A * p0 + 2 * B * p0) * p0_err
    err_A_p = (p * p * absL) * A_unc
    err_A_0 = (p0 * p0 * absL0) * A_unc
    err_B_p = (p * p) * B_unc
    err_B_0 = (p0 * p0) * B_unc

    delta_Rp = err_log + err_p_model + err_A_p + err_B_p
    delta_R0 = err_log + err_p0_model + err_A_0 + err_B_0

    # Exact denominator sensitivity for Q_p, Q_0
    err_denom_Qp = abs(R_p * (4 * L + 2) / ((p ** 5) * (L ** 3))) * p_err
    err_denom_Q0 = abs(R_0 * (4 * L0 + 2) / ((p0 ** 5) * (L0 ** 3))) * p0_err
    delta_Qp = delta_Rp / denom_p4L2 + err_denom_Qp
    delta_Q0 = delta_R0 / denom_04L2 + err_denom_Q0
    delta_Qdiff = delta_Q0 + 4 * abs(A) * A_unc

    # Exact denominator derivative for D(p) = p^4 (1 + |log p|):
    # For p < 1: D'(p) = p^3 [4(1+|log p|) - 1], so |d/dp(1/D(p))| = [4(1+|log p|)-1] / [p^5 (1+|log p|)^2]
    # For p >= 1: D'(p) = p^3 [4(1+|log p|) + 1]
    sgn_L = -1 if p < 1 else 1
    sgn_L0 = -1 if p0 < 1 else 1
    dD_dp_abs = abs(4 * (1 + absL) + sgn_L)
    dD_dp0_abs = abs(4 * (1 + absL0) + sgn_L0)
    err_denom_Tp_exact = abs(R_p) * dD_dp_abs * p_err / ((p ** 5) * ((1 + absL) ** 2))
    err_denom_Tp_upper4 = abs(R_p) * 4 * p_err / ((p ** 5) * (1 + absL))
    delta_Tp = delta_Rp / denom_Tp + err_denom_Tp_exact

    delta_R0_sub = (
        delta_R0
        + abs(8 * A * A * (p0 ** 3) * (L0 ** 2) + 4 * A * A * (p0 ** 3) * L0) * p0_err
        + 4 * abs(A) * (p0 ** 4) * (L0 ** 2) * A_unc
    )
    err_denom_T0_exact = abs(R0_sub) * dD_dp0_abs * p0_err / ((p0 ** 5) * ((1 + absL0) ** 2))
    err_denom_T0_upper4 = abs(R0_sub) * 4 * p0_err / ((p0 ** 5) * (1 + absL0))
    delta_T0 = delta_R0_sub / denom_T0 + err_denom_T0_exact

    # Verify V10 THRESHOLD rule: n >= 1 and p0 < 0.15
    expected_regime = "NON_THRESHOLD" if (n == 0 or p0 >= mp.mpf("0.15")) else "THRESHOLD"
    regime = row["regime"]
    if regime != expected_regime:
        raise ValueError(f"Regime mismatch at g={g_str}, sigma={sigma}, n={n}: CSV={regime} vs rule={expected_regime}")

    if regime != "THRESHOLD":
        st_R0 = st_Qp = st_Q0 = st_T0 = st_v13 = "NON_THRESHOLD"
    else:
        st_R0 = "RESOLVED" if delta_R0 <= mp.mpf("0.05") * abs(R_0) else "UNRESOLVED"
        st_Qp = "RESOLVED" if delta_Qp <= mp.mpf("0.005") * two_A2 else "UNRESOLVED"
        st_Q0 = "RESOLVED" if delta_Q0 <= mp.mpf("0.005") * two_A2 else "UNRESOLVED"
        st_T0 = "RESOLVED" if delta_T0 <= mp.mpf("0.05") * abs(T_0_diag) else "UNRESOLVED"
        if st_R0 == "RESOLVED" and st_Qp == "RESOLVED" and st_Q0 == "RESOLVED" and st_T0 == "RESOLVED":
            st_v13 = "RESOLVED"
        elif st_R0 == "RESOLVED" and st_Qp == "RESOLVED" and st_Q0 == "RESOLVED":
            st_v13 = "PARTIAL_RESOLVED"
        else:
            st_v13 = "UNRESOLVED"

    return {
        "source": row["source"],
        "run_id": f"{row['source']}_g{g_str}_s{sigma}_n{n}_dps{dps}",
        "g": g_str,
        "sigma": sigma,
        "n": n,
        "regime": regime,
        "dps": dps,
        "tol_int": row["tol_int"],
        "p0": row["p0"],
        "p": row["p_m1"],
        "A": mp.nstr(A, 72),
        "B": c["B_sigma"],
        "two_A_sq": mp.nstr(two_A2, 72),
        "p0_err": mp.nstr(p0_err, 8),
        "p_err": mp.nstr(p_err, 8),
        "B_unc": mp.nstr(B_unc, 8),
        "err_log": mp.nstr(err_log, 8),
        "err_p_model": mp.nstr(err_p_model, 8),
        "err_p0_model": mp.nstr(err_p0_model, 8),
        "err_A_p": mp.nstr(err_A_p, 8),
        "err_A_0": mp.nstr(err_A_0, 8),
        "err_B_p": mp.nstr(err_B_p, 8),
        "err_B_0": mp.nstr(err_B_0, 8),
        "err_denom_Qp": mp.nstr(err_denom_Qp, 8),
        "err_denom_Q0": mp.nstr(err_denom_Q0, 8),
        "err_denom_Tp_exact": mp.nstr(err_denom_Tp_exact, 8),
        "err_denom_Tp_upper4": mp.nstr(err_denom_Tp_upper4, 8),
        "err_denom_T0_exact": mp.nstr(err_denom_T0_exact, 8),
        "err_denom_T0_upper4": mp.nstr(err_denom_T0_upper4, 8),
        "err_B_in_Qp": mp.nstr(err_B_p / denom_p4L2, 8),
        "err_p_in_Qp": mp.nstr(err_log / denom_p4L2, 8),
        "R_p": mp.nstr(R_p, 55),
        "delta_R_p": mp.nstr(delta_Rp, 8),
        "R_0": mp.nstr(R_0, 55),
        "delta_R_0": mp.nstr(delta_R0, 8),
        "Q_p": mp.nstr(Q_p, 45),
        "delta_Q_p": mp.nstr(delta_Qp, 8),
        "Q_0": mp.nstr(Q_0, 45),
        "delta_Q_0": mp.nstr(delta_Q0, 8),
        "Q_diff": mp.nstr(Q_diff, 45),
        "delta_Q_diff": mp.nstr(delta_Qdiff, 8),
        "T_p_diag": mp.nstr(T_p_diag, 45),
        "delta_T_p": mp.nstr(delta_Tp, 8),
        "T_0_diag": mp.nstr(T_0_diag, 45),
        "delta_T_0": mp.nstr(delta_T0, 8),
        "status_R0": st_R0,
        "status_Qp": st_Qp,
        "status_Q0": st_Q0,
        "status_T0": st_T0,
        "status_v13": st_v13,
    }


def main():
    parser = argparse.ArgumentParser(description="V13.1 full-precision residual diagnostics.")
    parser.add_argument("--coeff-file", default="v13_1_coefficients.csv", help="Coefficient CSV inside data/ (falls back to v13_coefficients.csv).")
    args = parser.parse_args()

    c_path = DATA_DIR / args.coeff_file
    if not c_path.exists():
        c_path = DATA_DIR / "v13_coefficients.csv"
    with c_path.open(encoding="utf-8") as f:
        coeff_map = {(r["g"], int(r["sigma"])): r for r in csv.DictReader(f)}

    raw_rows = load_rows()
    out_rows = [analyze_row(r, coeff_map) for r in raw_rows]

    out_raw_path = DATA_DIR / "v13_1_residuals.csv"
    with out_raw_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    # Deduplicated latest view: later rows (V13 extra) supersede earlier V10 rows on identical (g, sigma, n)
    latest = {}
    for r in out_rows:
        latest[(r["g"], int(r["sigma"]), int(r["n"]))] = r
    latest_vals = sorted(latest.values(), key=lambda x: (float(x["g"]), int(x["sigma"]), int(x["n"])))

    out_latest_path = DATA_DIR / "v13_1_residuals_latest.csv"
    with out_latest_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(latest_vals[0].keys()))
        w.writeheader()
        w.writerows(latest_vals)

    n_tot = len(latest_vals)
    n_non = sum(1 for r in latest_vals if r["regime"] != "THRESHOLD")
    n_thr = n_tot - n_non
    n_r0 = sum(1 for r in latest_vals if r["status_R0"] == "RESOLVED")
    n_qp = sum(1 for r in latest_vals if r["status_Qp"] == "RESOLVED")
    n_q0 = sum(1 for r in latest_vals if r["status_Q0"] == "RESOLVED")
    n_t0 = sum(1 for r in latest_vals if r["status_T0"] == "RESOLVED")
    n_v13 = sum(1 for r in latest_vals if r["status_v13"] == "RESOLVED")

    print(f"Coefficients source: {c_path.name}")
    print(f"THRESHOLD criterion (from v10_run.py): n >= 1 and p_0 < 0.15")
    print(f"Wrote {len(out_rows)} raw rows -> {out_raw_path.name}; {n_tot} deduplicated rows -> {out_latest_path.name}")
    print(f"Unique levels: total={n_tot}, NON_THRESHOLD={n_non}, THRESHOLD={n_thr}")
    print(f"  status_R0 RESOLVED:  {n_r0}/{n_thr}")
    print(f"  status_Qp RESOLVED:  {n_qp}/{n_thr}")
    print(f"  status_Q0 RESOLVED:  {n_q0}/{n_thr}")
    print(f"  status_T0 RESOLVED:  {n_t0}/{n_thr}")
    print(f"  status_v13 RESOLVED: {n_v13}/{n_thr}")

    # List any threshold levels that are not RESOLVED
    unr = [r for r in latest_vals if r["regime"] == "THRESHOLD" and r["status_v13"] != "RESOLVED"]
    for r in unr:
        mp.mp.dps = 50
        rel_t0 = abs(mp.mpf(r["delta_T_0"]) / mp.mpf(r["T_0_diag"])) * 100
        print(
            f"  [NON-FULL] g={r['g']} s={r['sigma']} n={r['n']}: "
            f"R0={r['status_R0']} Qp={r['status_Qp']} Q0={r['status_Q0']} T0={r['status_T0']} "
            f"(rel_delta_T0={mp.nstr(rel_t0, 4)}%)"
        )

    print("\nDeepest RESOLVED threshold level per (g, sigma):")
    for g in ["0.5", "1", "1.5", "2", "2.5", "3", "4", "5"]:
        for sig in (0, 1):
            pts = [r for r in latest_vals if r["g"] == g and int(r["sigma"]) == sig and r["status_Q0"] == "RESOLVED"]
            if pts:
                last = sorted(pts, key=lambda x: int(x["n"]))[-1]
                mp.mp.dps = 60
                q0_norm = mp.mpf(last["Q_0"]) / mp.mpf(last["two_A_sq"])
                qp_norm = mp.mpf(last["Q_p"]) / mp.mpf(last["two_A_sq"])
                print(
                    f"  g={g:>3} s={sig}: n_max={last['n']} "
                    f"Q0/(2A^2)={mp.nstr(q0_norm, 7)} "
                    f"Qp/(2A^2)={mp.nstr(qp_norm, 5)} "
                    f"Tp={mp.nstr(mp.mpf(last['T_p_diag']), 6)} "
                    f"T0={mp.nstr(mp.mpf(last['T_0_diag']), 6)} "
                    f"[{last['status_v13']}]"
                )


if __name__ == "__main__":
    main()
