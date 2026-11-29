"""
Figure 2: Time-Dependent Biofilm Biomass Reduction Kinetics and Dose-Time Efficacy Heatmaps.
Generates publication-ready PNG (300 DPI) and vector PDF in ../figures/.
"""

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec
from matplotlib.colors import LinearSegmentedColormap

ROOT_DIR = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT_DIR / "data" / "biofilm_od570_clean.csv"
FIG_DIR = ROOT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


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

    times, concs = [20, 30, 60], [100, 200, 400]
    markers = {100: "o", 200: "s", 400: "D"}
    linestyles = {100: "--", 200: "-", 400: "-."}
    line_colors = {100: "#64748B", 200: "#0F766E", 400: "#B45309"}

    fig = plt.figure(figsize=(14.0, 9.6))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.15, 1.0], hspace=0.34, wspace=0.28)

    # Top row: Kinetic trajectories
    for col_idx, (df_sp, plbl, title_txt) in enumerate([
        (df_pa, "A", r"$\it{P.\ aeruginosa}$: Reduction Kinetics"),
        (df_bc, "B", r"$\it{B.\ cereus}$: Reduction Kinetics"),
    ]):
        ax = fig.add_subplot(gs[0, col_idx])
        for conc in concs:
            sub = df_sp[df_sp["Concentration_ppm"] == conc]
            means = [max(0.0, sub[sub["Contact_Time_min"] == t]["Biomass_Reduction_pct"].mean()) for t in times]
            sds = [sub[sub["Contact_Time_min"] == t]["Biomass_Reduction_pct"].std(ddof=1) for t in times]

            lower = np.maximum(-5, np.array(means) - np.array(sds))
            upper = np.minimum(100, np.array(means) + np.array(sds))
            ax.fill_between(times, lower, upper, color=line_colors[conc],
                            alpha=0.16 if conc == 200 else 0.10, zorder=1)
            ax.plot(
                times, means, color=line_colors[conc], linestyle=linestyles[conc],
                linewidth=2.8 if conc == 200 else 2.0, marker=markers[conc],
                markersize=8.5 if conc == 200 else 7.0, markeredgecolor="white",
                markeredgewidth=1.2, zorder=5 if conc == 200 else 3,
                label=f"{conc} ppm PAA" + (" (Optimal)" if conc == 200 else "")
            )

            y_off = 4.2 if conc == 200 else (-4.8 if conc == 400 else 0.0)
            ax.text(61.8, means[-1] + y_off, f"{conc} ppm ({means[-1]:.1f}%)",
                    va="center", ha="left", fontsize=8.4, fontweight="bold", color=line_colors[conc])

        ax.axvspan(57, 62, color="#FEF3C7", alpha=0.35, zorder=0)
        ax.set_xticks(times)
        ax.set_xticklabels(["20 min", "30 min", "60 min"], fontweight="bold")
        ax.set_xlim(16, 77.5)
        ax.set_ylim(-6, 86)
        ax.axhline(0, color="#999999", linewidth=0.8, linestyle=":")
        ax.set_xlabel("Contact Time (min)")
        ax.set_ylabel("Biofilm Biomass Reduction (%)")
        ax.yaxis.grid(True, linestyle="--", alpha=0.35, color="#AAAAAA")
        ax.set_title(f"{plbl}   {title_txt}", loc="left", pad=10)
        ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.5)

    # Bottom row: Annotated heatmaps
    cmap_pa = LinearSegmentedColormap.from_list("pa_map", ["#FFF5F7", "#F6B8C6", "#D95F7E", "#8C1D40"])
    cmap_bc = LinearSegmentedColormap.from_list("bc_map", ["#F5F3FF", "#C4B5FD", "#6D5BD0", "#2E1065"])

    for col_idx, (df_sp, plbl, title_txt, cmap_use) in enumerate([
        (df_pa, "C", r"$\it{P.\ aeruginosa}$: Dose–Time Efficacy Matrix (%)", cmap_pa),
        (df_bc, "D", r"$\it{B.\ cereus}$: Dose–Time Efficacy Matrix (%)", cmap_bc),
    ]):
        ax = fig.add_subplot(gs[1, col_idx])
        mat_m, mat_s = np.zeros((3, 3)), np.zeros((3, 3))
        for i, conc in enumerate(concs):
            for j, t in enumerate(times):
                vals = df_sp[(df_sp["Concentration_ppm"] == conc) & (df_sp["Contact_Time_min"] == t)]["Biomass_Reduction_pct"].values
                mat_m[i, j] = max(0.0, np.mean(vals))
                mat_s[i, j] = np.std(vals, ddof=1)

        im = ax.imshow(mat_m, cmap=cmap_use, vmin=0, vmax=75, aspect="auto")
        for i in range(3):
            for j in range(3):
                is_opt = (i == 1 and j == 2)
                ax.text(
                    j, i, f"{mat_m[i, j]:.1f}%{' ★' if is_opt else ''}\n(±{mat_s[i, j]:.1f})",
                    ha="center", va="center", fontsize=9.8,
                    fontweight="bold" if is_opt else "semibold",
                    color="white" if mat_m[i, j] > 42 else "#1A1A1A"
                )

        ax.add_patch(patches.Rectangle((1.52, 0.52), 0.96, 0.96,
                                       linewidth=2.8, edgecolor="#F59E0B", facecolor="none", zorder=6))
        ax.set_xticks(np.arange(3)); ax.set_xticklabels(["20 min", "30 min", "60 min"], fontweight="bold")
        ax.set_yticks(np.arange(3)); ax.set_yticklabels(["100 ppm", "200 ppm", "400 ppm"], fontweight="bold")
        ax.set_xticks(np.arange(-0.5, 3, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, 3, 1), minor=True)
        ax.grid(which="minor", color="white", linestyle="-", linewidth=2.5)
        ax.tick_params(which="minor", bottom=False, left=False)
        for sp in ax.spines.values():
            sp.set_visible(False)

        ax.set_xlabel("Contact Time")
        ax.set_ylabel("PAA Concentration")
        ax.set_title(f"{plbl}   {title_txt}", loc="left", pad=10)
        cbar = fig.colorbar(im, ax=ax, fraction=0.044, pad=0.03)
        cbar.set_label("Reduction (%)", fontsize=8.8, fontweight="bold")

    fig.subplots_adjust(top=0.93, bottom=0.07, left=0.07, right=0.95)
    fig.savefig(FIG_DIR / "Fig2_Kinetics_and_Efficacy_Landscape.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / "Fig2_Kinetics_and_Efficacy_Landscape.pdf", bbox_inches="tight")
    plt.close(fig)
    print("[OK] Generated Fig2_Kinetics_and_Efficacy_Landscape (.png & .pdf)")


if __name__ == "__main__":
    main()
