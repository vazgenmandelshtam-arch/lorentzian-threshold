#!/usr/bin/env python3
"""V13.1 clean publication & supplement vector plots (PDF and SVG).

All small differences (such as R_0 - 2 A^2 p_0^4 L_0^2) and ratios are evaluated in
mpmath from full-precision CSV strings before converting final coordinates to float.
Respects independent status flags status_Qp, status_Q0, and status_T0, marking
unresolved points with open symbols without clipping valid threshold data.
"""
import argparse
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp

CODE_DIR = Path(__file__).resolve().parent
SUPP_DIR = CODE_DIR.parent
DATA_DIR = SUPP_DIR / "data"

G_LIST = ["0.5", "1", "1.5", "2", "2.5", "3", "4", "5"]
COLORS = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#1f78b4"]

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "axes.labelsize": 12,
    "axes.titlesize": 12,
    "legend.fontsize": 10,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
})


def load_latest():
    p = DATA_DIR / "v13_1_residuals_latest.csv"
    if not p.exists():
        p = DATA_DIR / "v13_residuals.csv"
    with p.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    latest = {}
    for r in rows:
        latest[(r["g"], int(r["sigma"]), int(r["n"]))] = r
    return list(latest.values())


def load_coeffs():
    p = DATA_DIR / "v13_1_coefficients.csv"
    if not p.exists():
        p = DATA_DIR / "v13_coefficients.csv"
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load_near_crit():
    p = DATA_DIR / "near_critical.csv"
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def save_both(fig, fig_dir: Path, stem: str):
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def mp_coords(r):
    """Evaluate exact differences and scaled diagnostics in mpmath before converting to float."""
    mp.mp.dps = 120
    p0 = mp.mpf(r["p0"])
    p = mp.mpf(r["p"])
    L0 = mp.log(p0)
    L = mp.log(p)
    A = mp.mpf(r["A"])
    B = mp.mpf(r["B"])
    two_A2 = mp.mpf(r["two_A_sq"]) if "two_A_sq" in r else 2 * A * A
    log_ratio = mp.log(p / p0)
    R_p = mp.mpf(r["R_p"]) if len(r.get("R_p", "")) > 30 else (log_ratio - A * p * p * L - B * p * p)
    R_0 = mp.mpf(r["R_0"]) if len(r.get("R_0", "")) > 30 else (log_ratio - A * p0 * p0 * L0 - B * p0 * p0)

    R0_after_C = R_0 - two_A2 * (p0 ** 4) * (L0 ** 2)
    R0_after_A = log_ratio - A * p0 * p0 * L0
    Q_0 = R_0 / ((p0 ** 4) * (L0 ** 2))
    Q_p = R_p / ((p ** 4) * (L ** 2))

    return {
        "p0": float(p0),
        "p": float(p),
        "inv_abs_L0": float(1 / abs(L0)),
        "abs_log_ratio": float(abs(log_ratio)),
        "momentum_errors": [float(abs(mp.exp(shift - log_ratio) - 1)) for shift in
                            (mp.mpf(0), A*p0*p0*L0, A*p0*p0*L0+B*p0*p0,
                             A*p0*p0*L0+B*p0*p0+two_A2*p0**4*L0**2)],
        "abs_after_A": float(abs(R0_after_A)),
        "abs_R0": float(abs(R_0)),
        "abs_R0_after_C": float(abs(R0_after_C)),
        "abs_Rp": float(abs(R_p)),
        "Q0_norm": float(Q_0 / two_A2),
        "Qp_norm": float(Q_p / two_A2),
        "rel_delta_Q0_to_2A2": float(mp.mpf(r["delta_Q_0"]) / two_A2),
        "rel_delta_Qp_to_2A2": float(mp.mpf(r["delta_Q_p"]) / two_A2),
        "rel_delta_T0": float(abs(mp.mpf(r["delta_T_0"]) / mp.mpf(r["T_0_diag"]))) if mp.mpf(r["T_0_diag"]) != 0 else 0.0,
    }


def plot_coefficients(coeff_rows, fig_dir: Path):
    mp.mp.dps = 60
    g_vals = [float(g) for g in G_LIST]
    A_vals, C_vals, B0_vals, B1_vals = [], [], [], []
    cmap = {(r["g"], int(r["sigma"])): r for r in coeff_rows}
    for g in G_LIST:
        r0 = cmap[(g, 0)]
        r1 = cmap[(g, 1)]
        A = mp.mpf(r0["A_log"])
        A_vals.append(float(A))
        C_vals.append(float(2 * A * A))
        B0_vals.append(float(mp.mpf(r0["B_sigma"])))
        B1_vals.append(float(mp.mpf(r1["B_sigma"])))

    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.8))
    axes[0].semilogy(g_vals, A_vals, "-o", color="#1b9e77", ms=5, lw=1.4, label=r"$A(g) = \frac{g}{4s^2(1+s^2)}$")
    axes[0].semilogy(g_vals, C_vals, "--s", color="#7570b3", ms=5, lw=1.4, label=r"$C(g) = 2A(g)^2$")
    axes[0].set_xlabel(r"Coupling $g$")
    axes[0].set_ylabel("Coefficient value")
    axes[0].grid(True, which="both", alpha=0.25, lw=0.6)
    axes[0].legend(loc="upper right")

    axes[1].plot(g_vals, B0_vals, "-o", color="#d95f02", ms=5, lw=1.4, label=r"$B_0(g)$ (even, $\sigma=0$)")
    axes[1].plot(g_vals, B1_vals, "--s", color="#1f78b4", ms=5, lw=1.4, label=r"$B_1(g)$ (odd, $\sigma=1$)")
    axes[1].axhline(0.0, color="black", lw=0.7, ls=":")
    axes[1].set_xlabel(r"Coupling $g$")
    axes[1].set_ylabel(r"Parity constant $B_\sigma(g)$")
    axes[1].grid(True, alpha=0.25, lw=0.6)
    axes[1].legend(loc="lower right")

    fig.tight_layout()
    save_both(fig, fig_dir, "figure2")


def plot_error_progression(rows, fig_dir: Path):
    """Four successive relative momentum errors in separate parity panels."""
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 6.4), sharex="col")
    labels = [r"$p_0$", r"$p_0\exp(Ap_0^2 L_0)$",
              r"$p_0\exp(Ap_0^2 L_0+B_\sigma p_0^2)$",
              r"$p_0\exp(Ap_0^2 L_0+B_\sigma p_0^2+Cp_0^4L_0^2)$"]
    styles = [("#666666", ":", "^"), ("#7570b3", "-.", "d"),
              ("#d95f02", "--", "o"), ("#1b9e77", "-", "s")]
    for col, coupling in enumerate(["0.5", "2.5"]):
        for sig in [0, 1]:
            ax = axes[sig, col]
            pts = sorted([r for r in rows if r["g"] == coupling
                          and int(r["sigma"]) == sig and r["regime"] == "THRESHOLD"],
                         key=lambda r: int(r["n"]))
            values = [mp_coords(r)["momentum_errors"] for r in pts]
            for k, (color, line, mark) in enumerate(styles):
                ax.semilogy([int(r["n"]) for r in pts], [v[k] for v in values],
                            color=color, ls=line, marker=mark, ms=4, lw=1.2, label=labels[k])
            ax.set_title(rf"$g={coupling}$, $\sigma={sig}$")
            ax.grid(True, which="both", alpha=.23, lw=.5)
            if sig == 1:
                ax.set_xlabel(r"Node index $n$")
            if col == 0:
                ax.set_ylabel(r"$|p^{\mathrm{approx}}-p|/p$")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="lower center", ncol=2,
               bbox_to_anchor=(.5, 0), fontsize=10, frameon=False)
    fig.tight_layout(rect=(0, .12, 1, 1))
    save_both(fig, fig_dir, "figure3")


def plot_Q_convergence(rows, fig_dir: Path, stems=("fig_v13_Q_convergence", "figure4")):
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.1), sharex=True)
    y0_all, yp_all = [], []
    for gi, g in enumerate(G_LIST):
        col = COLORS[gi]
        for sig, ls, mk in ((0, "-", "o"), (1, "--", "s")):
            pts = sorted(
                [r for r in rows if r["g"] == g and int(r["sigma"]) == sig and r["regime"] == "THRESHOLD"],
                key=lambda x: int(x["n"]),
            )
            st_q0_key = "status_Q0" if "status_Q0" in pts[0] else "status_Qp"
            res0 = [r for r in pts if r[st_q0_key] == "RESOLVED"]
            unr0 = [r for r in pts if r[st_q0_key] != "RESOLVED"]
            resp = [r for r in pts if r["status_Qp"] == "RESOLVED"]
            unrp = [r for r in pts if r["status_Qp"] != "RESOLVED"]

            if res0:
                c0 = [mp_coords(r) for r in res0]
                x0 = [v["inv_abs_L0"] for v in c0]
                y0 = [v["Q0_norm"] for v in c0]
                y0_all.extend(y0)
                axes[0].plot(x0, y0, ls=ls, marker=mk, ms=4, lw=1.2, color=col, label=(rf"$g={g}$" if sig == 0 else None))
            if unr0:
                cu0 = [mp_coords(r) for r in unr0]
                axes[0].plot([v["inv_abs_L0"] for v in cu0], [v["Q0_norm"] for v in cu0], ls="none", marker=mk, ms=4.8, mfc="none", mec=col)
            if resp:
                cp = [mp_coords(r) for r in resp]
                xp = [v["inv_abs_L0"] for v in cp]
                yp = [v["Qp_norm"] for v in cp]
                yp_all.extend(yp)
                axes[1].plot(xp, yp, ls=ls, marker=mk, ms=4, lw=1.2, color=col, label=(rf"$g={g}$" if sig == 0 else None))
            if unrp:
                cup = [mp_coords(r) for r in unrp]
                axes[1].plot([v["inv_abs_L0"] for v in cup], [v["Qp_norm"] for v in cup], ls="none", marker=mk, ms=4.8, mfc="none", mec=col)

    axes[0].axhline(1.0, color="black", lw=1.1, ls=":", label=r"Explicit limit ($1$)")
    axes[1].axhline(0.0, color="black", lw=1.1, ls=":", label=r"Implicit limit ($0$)")
    axes[0].set_ylabel(r"$Q_0 / (2 A(g)^2)$")
    axes[1].set_ylabel(r"$Q_p / (2 A(g)^2)$")
    for ax in axes:
        ax.set_xlabel(r"$1 / |\log p_{n,\sigma}^{(0)}|$")
        ax.grid(True, alpha=0.25, lw=0.6)
        ax.set_xlim(left=0.0)
    # Use full data extent with clean margin so no threshold point is silently clipped
    if y0_all:
        axes[0].set_ylim(min(y0_all) - 0.05, max(y0_all) + 0.05)
    if yp_all:
        axes[1].set_ylim(min(yp_all) - 0.03, max(yp_all) + 0.03)
    axes[0].legend(ncol=2, loc="upper left", fontsize=9)
    axes[1].legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    for stem in stems:
        save_both(fig_dir=fig_dir, fig=fig, stem=stem) if stem == stems[-1] else (
            fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight"),
            fig.savefig(fig_dir / f"{stem}.svg", bbox_inches="tight"),
        )


def plot_remainder_log(rows, fig_dir: Path, stems=("fig_v13_remainder_log", "figure5")):
    """Plot normalized explicit and implicit fourth-order remainders versus 1/|log p_0|."""
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.1), sharex=True)
    y0_all, yp_all = [], []
    unr_xy = []
    for gi, g in enumerate(G_LIST):
        col = COLORS[gi]
        for sig, ls, mk in ((0, "-", "o"), (1, "--", "s")):
            pts = sorted(
                [r for r in rows if r["g"] == g and int(r["sigma"]) == sig and r["regime"] == "THRESHOLD"],
                key=lambda x: int(x["n"]),
            )
            res_pts = [r for r in pts if r["status_T0"] == "RESOLVED"]
            unr_pts = [r for r in pts if r["status_T0"] != "RESOLVED"]

            def calc_norm(r):
                mp.mp.dps = 120
                p0 = mp.mpf(r["p0"])
                pv = mp.mpf(r["p"])
                L0 = mp.log(p0)
                L = mp.log(pv)
                A = mp.mpf(r["A"])
                B = mp.mpf(r["B"])
                two_A2 = mp.mpf(r["two_A_sq"]) if "two_A_sq" in r else 2 * A * A
                lr = mp.log(pv / p0)
                Rp = mp.mpf(r["R_p"]) if len(r.get("R_p", "")) > 30 else (lr - A * pv * pv * L - B * pv * pv)
                R0 = mp.mpf(r["R_0"]) if len(r.get("R_0", "")) > 30 else (lr - A * p0 * p0 * L0 - B * p0 * p0)
                x = float(1 / abs(L0))
                t0 = float((R0 - two_A2 * (p0 ** 4) * (L0 ** 2)) / ((p0 ** 4) * (1 + abs(L0))))
                tp = float(Rp / ((pv ** 4) * (1 + abs(L))))
                return x, t0, tp

            if res_pts:
                c_res = [calc_norm(r) for r in res_pts]
                y0_all.extend(v[1] for v in c_res)
                axes[0].plot(
                    [v[0] for v in c_res], [v[1] for v in c_res],
                    ls=ls, marker=mk, ms=4, lw=1.2, color=col,
                    label=(rf"$g={g}$" if sig == 0 else None),
                )
            if unr_pts:
                c_unr = [calc_norm(r) for r in unr_pts]
                y0_all.extend(v[1] for v in c_unr)
                unr_xy.extend((v[0], v[1]) for v in c_unr)

            c_all = [calc_norm(r) for r in pts]
            yp_all.extend(v[2] for v in c_all)
            axes[1].plot(
                [v[0] for v in c_all], [v[2] for v in c_all],
                ls=ls, marker=mk, ms=4, lw=1.2, color=col,
                label=(rf"$g={g}$" if sig == 0 else None),
            )

    if unr_xy:
        axes[0].plot(
            [v[0] for v in unr_xy], [v[1] for v in unr_xy],
            ls="none", marker="^", ms=6.5, mfc="none", mec="red", mew=1.3,
            label=r"Unresolved $T_0$",
        )

    for ax in axes:
        ax.axhline(0.0, color="black", lw=0.7, ls=":")
        ax.grid(True, alpha=0.25, lw=0.6)
        ax.set_xlabel(r"$1 / |\log p_0|$")
        ax.set_xlim(left=0.0)
    if y0_all:
        span0 = max(y0_all) - min(y0_all)
        axes[0].set_ylim(min(y0_all) - 0.08 * span0, max(y0_all) + 0.08 * span0)
    if yp_all:
        spanp = max(yp_all) - min(yp_all)
        axes[1].set_ylim(min(yp_all) - 0.08 * spanp, max(yp_all) + 0.10 * spanp)
    axes[0].set_ylabel(r"$(R_0 - 2A^2 p_0^4 L_0^2) / [p_0^4 (1 + |L_0|)]$")
    axes[1].set_ylabel(r"$R_p / [p^4 (1 + |L|)]$")
    axes[0].legend(ncol=2, loc="center right", fontsize=8.5)
    axes[1].legend(ncol=2, loc="lower right", fontsize=8.5)
    fig.tight_layout()
    for stem in stems[:-1]:
        fig_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight")
        fig.savefig(fig_dir / f"{stem}.svg", bbox_inches="tight")
    save_both(fig, fig_dir, stems[-1])


def plot_near_critical(nc_rows, fig_dir: Path):
    mp.mp.dps = 50
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.8), sharex=True)
    for sig, col, mk, lbl in ((0, "#d95f02", "o", r"Even ($\sigma=0$)"), (1, "#1f78b4", "s", r"Odd ($\sigma=1$)")):
        pts = sorted([r for r in nc_rows if int(r["sigma"]) == sig], key=lambda x: float(x["s"]))
        sv = [float(r["s"]) for r in pts]
        iv = [float(mp.mpf(r["I_over_A2"])) for r in pts]
        s2b = [float(mp.mpf(r["s2_times_B_sigma"])) for r in pts]
        lim_i = float(mp.mpf(pts[0]["limit_exact"]))
        lim_s2b = float(-mp.mpf("0.25") * (mp.log(2) - mp.mpf("0.5") - mp.euler / 4 + ((-1) ** (sig + 1)) * mp.pi / 8))

        axes[0].semilogx(sv, iv, marker=mk, ms=4.5, lw=1.3, color=col, label=lbl)
        axes[0].axhline(lim_i, color=col, lw=1.0, ls=":", label=rf"$\lim \mathcal{{I}}_{sig}/|\mathcal{{A}}_{{{sig},-}}|^2 \approx {lim_i:.4f}$")
        axes[1].semilogx(sv, s2b, marker=mk, ms=4.5, lw=1.3, color=col, label=lbl)
        axes[1].axhline(lim_s2b, color=col, lw=1.0, ls=":", label=rf"$\lim s^2 B_{sig} \approx {lim_s2b:.4f}$")

    for ax in axes:
        ax.set_xlabel(r"$s = \sqrt{g - 1/4}$")
        ax.grid(True, which="both", alpha=0.25, lw=0.6)
    axes[0].set_ylabel(r"$\mathcal{I}_\sigma(1/4+s^2) / |\mathcal{A}_{\sigma,-}(s)|^2$")
    axes[1].set_ylabel(r"$s^2 B_\sigma(1/4+s^2)$")
    axes[0].legend(loc="center left", fontsize=9)
    axes[1].legend(loc="center left", fontsize=9)
    fig.tight_layout()
    save_both(fig, fig_dir, "figure6")


def plot_error_budget(rows, fig_dir: Path):
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.2), sharex=True)
    for gi, g in enumerate(G_LIST):
        col = COLORS[gi]
        for sig, mk in ((0, "o"), (1, "s")):
            pts = sorted(
                [r for r in rows if r["g"] == g and int(r["sigma"]) == sig and r["regime"] == "THRESHOLD"],
                key=lambda x: int(x["n"]),
            )
            c = [mp_coords(r) for r in pts]
            x = [int(r["n"]) for r in pts]
            ls = "-" if sig == 0 else "--"
            lbl = rf"$g={g}$" if sig == 0 else None
            axes[0].semilogy(x, [v["rel_delta_Qp_to_2A2"] for v in c], ls=ls, marker=mk, ms=4, lw=1.1, color=col, label=lbl)
            axes[1].semilogy(x, [v["rel_delta_T0"] for v in c], ls=ls, marker=mk, ms=4, lw=1.1, color=col, label=lbl)
    axes[0].axhline(0.005, color="black", lw=1.2, ls=":", label=r"$\delta Q_p / (2A^2) = 0.005$")
    axes[1].axhline(0.05, color="black", lw=1.2, ls=":", label=r"$\delta T_0 / |T_0^{\mathrm{diag}}| = 0.05$")
    axes[0].set_ylabel(r"Propagated uncertainty $\delta Q_p / (2 A(g)^2)$")
    axes[1].set_ylabel(r"Relative uncertainty $\delta T_0 / |T_0^{\mathrm{diag}}|$")
    for ax in axes:
        ax.set_xlabel(r"Node index $n$")
        ax.grid(True, which="both", alpha=0.25, lw=0.5)
        ax.legend(ncol=2, loc="upper left", fontsize=7.0)
    fig.tight_layout()
    save_both(fig, fig_dir, "fig_v13_error_budget")


def main():
    parser = argparse.ArgumentParser(description="Generate V13.1 vector figures.")
    parser.add_argument("--fig-dir", default=str(SUPP_DIR / "figures"), help="Output figure directory.")
    args = parser.parse_args()
    fig_dir = Path(args.fig_dir)

    rows = load_latest()
    coeff_rows = load_coeffs()
    nc_rows = load_near_crit()

    plot_coefficients(coeff_rows, fig_dir)
    plot_error_progression(rows, fig_dir)
    plot_Q_convergence(rows, fig_dir)
    plot_remainder_log(rows, fig_dir)
    plot_near_critical(nc_rows, fig_dir)
    plot_error_budget(rows, fig_dir)
    print(f"Saved clean vector PDF/SVG plots to {fig_dir}")


if __name__ == "__main__":
    main()
