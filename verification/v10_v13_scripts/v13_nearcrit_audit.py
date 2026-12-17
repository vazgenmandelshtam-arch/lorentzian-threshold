#!/usr/bin/env python3
"""V13 numerical check for:
1) Exact O(p0^4 |log p0|) remainder after subtracting 2*A(g)^2 * p0^4 * log(p0)^2 in residuals.csv.
2) Piece-by-piece near-critical s -> 0+ limit of I_sigma(g) / |A_sigma(s)|^2.
"""
import csv
import mpmath as mp


def check_fourth_order_residuals():
    mp.mp.dps = 35
    coeffs = {
        (r["g"], int(r["sigma"])): r
        for r in csv.DictReader(open(r"C:\projects\cm\quant\coefficients.csv", encoding="utf-8"))
    }
    res = list(csv.DictReader(open(r"C:\projects\cm\quant\residuals.csv", encoding="utf-8")))
    print("=== Residual check: (r_signed - 2 A(g)^2 p0^4 log^2 p0) / (p0^4 |log p0|) ===")
    for g in ["0.5", "1", "1.5", "2", "2.5", "3", "4", "5"]:
        for sig in (0, 1):
            A = mp.mpf(coeffs[(g, sig)]["A_log"])
            pts = [r for r in res if r["g"] == g and int(r["sigma"]) == sig and r["status"] == "RESOLVED"]
            vals = []
            for x in pts[-4:]:
                p0 = mp.mpf(x["p0"])
                r_val = mp.mpf(x["r_signed"])
                rem = r_val - 2 * A * A * (p0**4) * (mp.log(p0) ** 2)
                scaled = rem / ((p0**4) * abs(mp.log(p0)))
                vals.append(f"n={x['n']}:{mp.nstr(scaled, 6)}")
            print(f"g={g:>3} s={sig}: " + ", ".join(vals))


def check_near_critical_pieces():
    mp.mp.dps = 30
    print("\n=== Near-critical decomposition as s -> 0+ (g = 1/4 + s^2) ===")
    for s_str in ["1e-1", "1e-2", "1e-3", "1e-4", "1e-5", "1e-6"]:
        s = mp.mpf(s_str)
        g = mp.mpf("0.25") + s * s
        for sig in (0, 1):
            target = mp.mpf("0.75") * mp.log(2) - mp.mpf("0.375") + ((-1) ** (sig + 1)) * mp.pi / 8
            a_h = (sig - mp.mpf("0.5") + 1j * s) / 2
            b_h = mp.conj(a_h)
            c_h = sig + mp.mpf("0.5")
            A_conn = (
                mp.gamma(c_h)
                * mp.gamma(-1j * s)
                / (
                    mp.gamma((sig - mp.mpf("0.5") - 1j * s) / 2)
                    * mp.gamma((sig + mp.mpf("1.5") - 1j * s) / 2)
                )
            )
            norm_A2 = mp.re(A_conn * mp.conj(A_conn))
            a_m = g / (4 * (1 + 1j * s))
            a_p = mp.conj(a_m)

            def phi(u):
                return mp.re(mp.power(u, sig) * mp.hyp2f1(a_h, b_h, c_h, -u * u))

            def S_sub(u):
                return mp.re(
                    2 * mp.re(A_conn * A_conn * mp.power(u, 1 - 2j * s) * (1 + 2 * a_m / (u * u)))
                    + 2 * norm_A2 * (u + (a_m + a_p) / u)
                )

            Pi_1 = mp.re(
                2 * mp.re(A_conn * A_conn * (1 / (2 - 2j * s) + 2 * a_m / (-2j * s))) + norm_A2
            )
            p01 = mp.quad(lambda u: phi(u) ** 2, [0, mp.mpf("0.5"), 1], method="gauss-legendre")
            # u = 1/w maps [1, inf) -> [0, 1] with du = dw / w^2; integrand is O(w) at w -> 0+
            ptail = mp.quad(
                lambda w: (phi(1 / w) ** 2 - S_sub(1 / w)) / (w * w),
                [0, mp.mpf("0.2"), mp.mpf("0.5"), 1],
                method="gauss-legendre",
            )
            ratio = (p01 - Pi_1 + ptail) / norm_A2
            print(
                f"s={s_str:>4} sig={sig}: "
                f"p01/|A|^2={mp.nstr(p01/norm_A2, 5):>11}, "
                f"tail/|A|^2={mp.nstr(ptail/norm_A2, 5):>12}, "
                f"-Pi1/|A|^2={mp.nstr(-Pi_1/norm_A2, 12)}, "
                f"diff_to_limit={mp.nstr(ratio - target, 6)}"
            )


if __name__ == "__main__":
    check_fourth_order_residuals()
    check_near_critical_pieces()
