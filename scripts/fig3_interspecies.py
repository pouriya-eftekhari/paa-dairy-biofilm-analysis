"""
Figure 3: Interspecies Comparison of Biofilm Susceptibility (200 ppm t-tests & 9-condition Dumbbell).
Generates publication-ready PNG (300 DPI) and vector PDF in ../figures/.
"""

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

ROOT_DIR = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT_DIR / "data" / "biofilm_od570_clean.csv"
FIG_DIR = ROOT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def p_stars(p: float) -> str:
    return "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))


def fmt_p(p: float) -> str:
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def main():
    df_all = pd.read_csv(DATA_PATH)
    df_pa = df_all[df_all["Species"] == "Pseudomonas aeruginosa"].copy()
    df_bc = df_all[df_all["Species"] == "Bacillus cereus"].copy()

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.5,
        "axes.labelweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.facecolor": "white",
    })

    pa_color = "#C84B6E"
    bc_color = "#52489C"
    times, concs = [20, 30, 60], [100, 200, 400]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.6, 5.8),
        gridspec_kw={"width_ratios": [1.0, 1.18], "wspace": 0.28}
    )

    # Panel A: Direct comparison at 200 ppm
    x, w = np.arange(len(times)), 0.32
    pa_m, pa_s, bc_m, bc_s = [], [], [], []

    for idx_t, t in enumerate(times):
        v_pa = df_pa[(df_pa["Concentration_ppm"] == 200) & (df_pa["Contact_Time_min"] == t)]["Biomass_Reduction_pct"].values
        v_bc = df_bc[(df_bc["Concentration_ppm"] == 200) & (df_bc["Contact_Time_min"] == t)]["Biomass_Reduction_pct"].values
        pa_m.append(np.mean(v_pa)); pa_s.append(np.std(v_pa, ddof=1))
        bc_m.append(np.mean(v_bc)); bc_s.append(np.std(v_bc, ddof=1))

        jit = np.linspace(-0.07, 0.07, len(v_pa))
        ax1.scatter(np.full(len(v_pa), x[idx_t] - w/2) + jit, v_pa,
                    color="white", edgecolor="#1A1A1A", s=34, linewidth=1.1, zorder=5)
        ax1.scatter(np.full(len(v_bc), x[idx_t] + w/2) + jit, v_bc,
                    color="white", edgecolor="#1A1A1A", s=34, linewidth=1.1, zorder=5)

        _, p_val = stats.ttest_ind(v_pa, v_bc)
        sig_str = f"{p_stars(p_val)} ({fmt_p(p_val)})"
        y_top = max(np.max(v_pa), np.max(v_bc), pa_m[-1] + pa_s[-1], bc_m[-1] + bc_s[-1]) + 4.5
        h = 2.2
        ax1.plot([x[idx_t]-w/2, x[idx_t]-w/2, x[idx_t]+w/2, x[idx_t]+w/2],
                 [y_top, y_top+h, y_top+h, y_top], color="#222222", lw=1.2)
        ax1.text(x[idx_t], y_top + h + 1.0, sig_str, ha="center", va="bottom",
                 fontsize=8.3, fontweight="bold", color="#111111" if p_val < 0.05 else "#666666")

    ax1.bar(x - w/2, pa_m, yerr=pa_s, width=w*0.92, color=pa_color, edgecolor="#1A1A1A",
            linewidth=0.95, capsize=4, error_kw={"elinewidth": 1.2, "ecolor": "#222222"},
            label=r"$\it{P.\ aeruginosa}$ (Gram−)", zorder=3)
    ax1.bar(x + w/2, bc_m, yerr=bc_s, width=w*0.92, color=bc_color, edgecolor="#1A1A1A",
            linewidth=0.95, capsize=4, error_kw={"elinewidth": 1.2, "ecolor": "#222222"},
            label=r"$\it{B.\ cereus}$ (Gram+)", zorder=3)

    for i in range(3):
        ax1.text(x[i] - w/2, 4.0, f"{pa_m[i]:.1f}%", ha="center", va="bottom",
                 fontsize=8.5, fontweight="bold", color="white", zorder=6)
        ax1.text(x[i] + w/2, 4.0, f"{bc_m[i]:.1f}%", ha="center", va="bottom",
                 fontsize=8.5, fontweight="bold", color="white", zorder=6)

    ax1.set_xticks(x); ax1.set_xticklabels(["20 min", "30 min", "60 min"], fontweight="bold")
    ax1.set_xlabel("Contact Time at Optimal 200 ppm PAA")
    ax1.set_ylabel("Biofilm Biomass Reduction (%)")
    ax1.set_ylim(0, 92)
    ax1.yaxis.grid(True, linestyle="--", alpha=0.35, color="#AAAAAA", zorder=0)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=9)
    ax1.set_title(r"A   Optimal Dose Comparison (200 ppm; $\it{t}$-tests)", loc="left", pad=10)

    # Panel B: Cleveland Dumbbell across all 9 conditions
    cond_labels, pa_vals_all, bc_vals_all, pvals_all = [], [], [], []
    for conc in concs:
        for t in times:
            cond_labels.append(f"{conc} ppm  |  {t} min")
            v_pa = df_pa[(df_pa["Concentration_ppm"] == conc) & (df_pa["Contact_Time_min"] == t)]["Biomass_Reduction_pct"].values
            v_bc = df_bc[(df_bc["Concentration_ppm"] == conc) & (df_bc["Contact_Time_min"] == t)]["Biomass_Reduction_pct"].values
            pa_vals_all.append(max(0.0, np.mean(v_pa)))
            bc_vals_all.append(max(0.0, np.mean(v_bc)))
            _, pv = stats.ttest_ind(v_pa, v_bc)
            pvals_all.append(pv)

    y_pos = np.arange(len(cond_labels))[::-1]
    ax2.axhspan(5.5, 8.5, color="#F8FAFC", zorder=0)
    ax2.axhspan(2.5, 5.5, color="#EFF6FF", alpha=0.65, zorder=0)
    ax2.axhspan(-0.5, 2.5, color="#F8FAFC", zorder=0)

    for yp, pv_pa, pv_bc, p_v in zip(y_pos, pa_vals_all, bc_vals_all, pvals_all):
        delta = pv_bc - pv_pa
        ax2.plot([pv_pa, pv_bc], [yp, yp], color="#334155" if p_v < 0.05 else "#94A3B8",
                 linewidth=2.6 if p_v < 0.05 else 1.8, zorder=2)
        sig_mark = f" {p_stars(p_v)}" if p_v < 0.05 else ""
        ax2.text((pv_pa + pv_bc) / 2, yp + 0.22, f"+{delta:.1f}%{sig_mark}", ha="center", va="bottom",
                 fontsize=7.9, fontweight="bold" if p_v < 0.05 else "normal",
                 color="#1E293B" if p_v < 0.05 else "#64748B")

    ax2.scatter(pa_vals_all, y_pos, color=pa_color, edgecolor="white", s=95,
                linewidth=1.3, marker="o", label=r"$\it{P.\ aeruginosa}$ (Gram−)", zorder=4)
    ax2.scatter(bc_vals_all, y_pos, color=bc_color, edgecolor="white", s=95,
                linewidth=1.3, marker="D", label=r"$\it{B.\ cereus}$ (Gram+)", zorder=4)

    ax2.set_yticks(y_pos); ax2.set_yticklabels(cond_labels, fontweight="semibold", fontsize=8.8)
    ax2.set_xlabel("Mean Biofilm Biomass Reduction (%)")
    ax2.set_xlim(-4, 78)
    ax2.xaxis.grid(True, linestyle="--", alpha=0.4, color="#AAAAAA", zorder=0)
    ax2.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.8)
    ax2.set_title(r"B   Susceptibility Gap ($\Delta$ = $\it{B.\ cereus}$ − $\it{P.\ aeruginosa}$)", loc="left", pad=10)

    fig.subplots_adjust(top=0.90, bottom=0.12, left=0.06, right=0.98)
    fig.savefig(FIG_DIR / "Fig3_Interspecies_Comparison.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / "Fig3_Interspecies_Comparison.pdf", bbox_inches="tight")
    plt.close(fig)
    print("[OK] Generated Fig3_Interspecies_Comparison (.png & .pdf)")


if __name__ == "__main__":
    main()
