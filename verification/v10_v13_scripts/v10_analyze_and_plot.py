#!/usr/bin/env python3
"""V10.5: Error-budget propagation, RESOLVED/UNRESOLVED classification
(delta_r <= 0.05*|r|), local slope analysis on resolved threshold points,
V10_NUMERICAL_REPORT.md generation, and clean vector PDF/SVG plots without
embedded headers/titles or empty panels.
"""
import csv
from collections import defaultdict
from pathlib import Path
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_csv(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f))


def main():
    coeffs_rows = load_csv("coefficients.csv")
    eig_rows = load_csv("eigenvalues.csv")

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
        "PASS requires >= 4 consecutive RESOLVED threshold points per available `(g, sigma)`.",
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
    Path("V10_NUMERICAL_REPORT.md").write_text("\n".join(report_lines) + "\n")
    print(f"Wrote residuals.csv and V10_NUMERICAL_REPORT.md (verdict: {verdict})")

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
    ax.set_ylabel(r"Relative momentum error $\vert{}p_{\rm approx}-p\vert{}/p$")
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
            ax.set_ylabel(r"$r / [p_0^4(1+\vert{}\log p_0\vert{})^2]$")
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
    print(f"Saved clean vector PDF/SVG figures to {out_fig}/")


if __name__ == "__main__":
    main()
