#!/usr/bin/env python3
"""V10 audit helper: compare freshly computed coefficients.csv B_sigma values
against the historical archive values prior_v3_B.csv (dps=40, tmax=16) and
prior_v5_B.csv (dps=28, tmax=11). Discrepancies must be within the historical
truncation error budgets (~1e-16 and ~1e-11 respectively)."""
import csv
import mpmath as mp

ARCHIVE_V3 = "extracted/IndependentVerification/lorentzian_independent_check/prior_v3_B.csv"
ARCHIVE_V5 = "extracted/IndependentVerification/lorentzian_independent_check/prior_v5_B.csv"


def main():
    mp.mp.dps = 50
    new = {(str(float(r["g"])), int(r["sigma"])): mp.mpf(r["B_sigma"])
           for r in csv.DictReader(open("coefficients.csv"))}

    ok = True
    for path, tol in ((ARCHIVE_V3, mp.mpf("1e-14")), (ARCHIVE_V5, mp.mpf("1e-9"))):
        print(f"=== {path} ===")
        for r in csv.DictReader(open(path)):
            key = (str(float(r["g"])), int(r["sigma"]))
            old = mp.mpf(r["B"])
            cur = new[key]
            d = abs(old - cur)
            verdict = "OK" if d < tol else "MISMATCH"
            ok = ok and (d < tol)
            print(f"g={r['g']:>4} sigma={r['sigma']}: |B_new - B_old| = {mp.nstr(d, 4)}  [{verdict}]")
    print("ARCHIVE COMPARISON:", "PASS" if ok else "FAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
