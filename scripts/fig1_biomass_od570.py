"""
Figure 1: Remaining Biofilm Biomass (OD570) under Peracetic Acid (PAA) Treatment.
Generates publication-ready PNG (300 DPI) and vector PDF in ../figures/.
"""

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import studentized_range
import statsmodels.api as sm
from statsmodels.formula.api import ols

ROOT_DIR = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT_DIR / "data" / "biofilm_od570_clean.csv"
FIG_DIR = ROOT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def run_anova_and_tukey(df: pd.DataFrame):
    model = ols("OD570 ~ C(Concentration_ppm) * C(Contact_Time_min)", data=df).fit()
    anova = sm.stats.anova_lm(model, typ=2)
    mse = anova.loc["Residual", "sum_sq"] / anova.loc["Residual", "df"]
    df_err = anova.loc["Residual", "df"]

    levels = sorted(df["Concentration_ppm"].unique())
    means = df.groupby("Concentration_ppm")["OD570"].mean()
    counts = df.groupby("Concentration_ppm")["OD570"].count()
    tukey_c = {}
    for i in range(len(levels)):
        for j in range(i + 1, len(levels)):
            l1, l2 = levels[i], levels[j]
            se = np.sqrt(mse * 0.5 * (1 / counts[l1] + 1 / counts[l2]))
            q = abs(means[l2] - means[l1]) / se
            tukey_c[(l1, l2)] = float(studentized_range.sf(q, len(levels), df_err))
    return anova, tukey_c


def p_stars(p: float) -> str:
    return "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))


def fmt_p(p: float) -> str:
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def main():
    df_all = pd.read_csv(DATA_PATH)
    df_pa = df_all[df_all["Species"] == "Pseudomonas aeruginosa"].copy()
    df_bc = df_all[df_all["Species"] == "Bacillus cereus"].copy()

    anova_pa, tuk_pa = run_anova_and_tukey(df_pa)
    anova_bc, tuk_bc = run_anova_and_tukey(df_bc)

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

    conc_colors = {100: "#6BAED6", 200: "#1F78B4", 400: "#08306B"}
    times, concs = [20, 30, 60], [100, 200, 400]
    x_base, bar_w = np.arange(len(times)), 0.205

    fig, axes = plt.subplots(1, 2, figsize=(13.6, 6.0), gridspec_kw={"wspace": 0.20})
    configs = [
        (axes[0], df_pa, anova_pa, tuk_pa, "A", r"$\it{Pseudomonas\ aeruginosa}$ (Gram-negative)", 5.55, "#C84B6E"),
        (axes[1], df_bc, anova_bc, tuk_bc, "B", r"$\it{Bacillus\ cereus}$ (Gram-positive)", 3.15, "#52489C"),
    ]

    for ax, df_sp, anova_res, tuk_c, plbl, title_txt, ymax, accent in configs:
        ctrl_map = df_sp.groupby("Contact_Time_min")["Control_OD570"].first().to_dict()
        blank_map = df_sp.groupby("Contact_Time_min")["Blank_OD570"].first().to_dict()

        ctrl_vals = [ctrl_map[t] for t in times]
        ax.bar(
            x_base - 1.5 * bar_w, ctrl_vals, width=bar_w * 0.90,
            color="#E0E0E0", edgecolor="#4D4D4D", linewidth=1.0, hatch="///",
            label="Untreated Control", zorder=2
        )

        for idx_c, conc in enumerate(concs):
            offset = (-0.5 + idx_c) * bar_w
            means, sds, max_pts = [], [], []
            for idx_t, t in enumerate(times):
                vals = df_sp[(df_sp["Concentration_ppm"] == conc) & (df_sp["Contact_Time_min"] == t)]["OD570"].values
                means.append(np.mean(vals))
                sds.append(np.std(vals, ddof=1))
                max_pts.append(np.max(vals))
                jitter = np.linspace(-bar_w * 0.18, bar_w * 0.18, len(vals))
                ax.scatter(
                    np.full(len(vals), x_base[idx_t] + offset) + jitter, vals,
                    color="white", edgecolor="#1A1A1A", s=30, linewidth=1.05, zorder=5
                )

            bars = ax.bar(
                x_base + offset, means, yerr=sds, width=bar_w * 0.90,
                color=conc_colors[conc], edgecolor="#1A1A1A", linewidth=0.9,
                capsize=3.2, error_kw={"elinewidth": 1.1, "ecolor": "#222222", "capthick": 1.05},
                label=f"{conc} ppm PAA", zorder=3
            )

            for b, m, s, mx in zip(bars, means, sds, max_pts):
                ax.text(
                    b.get_x() + b.get_width() / 2, max(m + s, mx) + ymax * 0.018,
                    f"{m:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="semibold"
                )

        for x_c, cv in zip(x_base - 1.5 * bar_w, ctrl_vals):
            ax.text(
                x_c, cv + ymax * 0.018, f"{cv:.2f}", ha="center", va="bottom",
                fontsize=7.8, color="#444444", fontweight="semibold"
            )

        mean_blank = float(np.mean(list(blank_map.values())))
        ax.axhline(mean_blank, color="#B22222", linestyle="--", linewidth=1.15, zorder=4)
        ax.text(
            2.44, mean_blank + ymax * 0.014, f"BHI Blank ({mean_blank:.2f})",
            ha="right", va="bottom", fontsize=7.8, color="#991F1F", style="italic",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.2), zorder=6
        )

        f_c, p_c = anova_res.loc["C(Concentration_ppm)", "F"], anova_res.loc["C(Concentration_ppm)", "PR(>F)"]
        f_t, p_t = anova_res.loc["C(Contact_Time_min)", "F"], anova_res.loc["C(Contact_Time_min)", "PR(>F)"]
        f_i, p_i = anova_res.loc["C(Concentration_ppm):C(Contact_Time_min)", "F"], anova_res.loc["C(Concentration_ppm):C(Contact_Time_min)", "PR(>F)"]

        banner = (
            f"Two-way ANOVA (df=18):  Conc F={f_c:.2f} ({fmt_p(p_c)})  |  "
            f"Time F={f_t:.2f} ({fmt_p(p_t)})  |  Conc×Time F={f_i:.2f} ({fmt_p(p_i)})\n"
            f"Marginal Tukey HSD (Conc):  100 vs 200 ppm ({p_stars(tuk_c[(100,200)])})  •  "
            f"100 vs 400 ppm ({p_stars(tuk_c[(100,400)])})  •  200 vs 400 ppm ({p_stars(tuk_c[(200,400)])})"
        )
        ax.text(
            0.50, 0.975, banner, transform=ax.transAxes, ha="center", va="top",
            fontsize=6.9, linespacing=1.45, color="#1F2933",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA",
                      edgecolor=accent, linewidth=1.1, alpha=0.98)
        )

        ax.set_xticks(x_base)
        ax.set_xticklabels([f"{t} min" for t in times], fontweight="bold")
        ax.set_xlabel("Contact Time")
        ax.set_ylabel(r"Remaining Biofilm Biomass ($\mathrm{OD}_{570}$)")
        ax.set_ylim(0, ymax)
        ax.set_xlim(-0.52, 2.52)
        ax.yaxis.grid(True, linestyle="--", alpha=0.35, color="#AAAAAA", zorder=0)
        ax.set_title(f"{plbl}   {title_txt}", loc="left", pad=10)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.985), ncol=4, frameon=False)
    fig.subplots_adjust(top=0.86, bottom=0.11, left=0.06, right=0.98)

    fig.savefig(FIG_DIR / "Fig1_Biofilm_Biomass_OD570.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / "Fig1_Biofilm_Biomass_OD570.pdf", bbox_inches="tight")
    plt.close(fig)
    print("[OK] Generated Fig1_Biofilm_Biomass_OD570 (.png & .pdf)")


if __name__ == "__main__":
    main()
