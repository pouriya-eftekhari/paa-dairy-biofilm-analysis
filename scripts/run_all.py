"""
Master runner script: reproduces all statistical verification metrics and Figures 1–3.
Usage:
    python scripts/run_all.py
"""

from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
import statsmodels.api as sm
from statsmodels.formula.api import ols

import fig1_biomass_od570
import fig2_kinetics_heatmap
import fig3_interspecies

ROOT_DIR = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT_DIR / "data" / "biofilm_od570_clean.csv"


def print_statistical_report():
    df_all = pd.read_csv(DATA_PATH)
    print("=" * 72)
    print("STATISTICAL VERIFICATION REPORT (Two-way ANOVA on OD570, n = 3)")
    print("=" * 72)
    for sp in ["Pseudomonas aeruginosa", "Bacillus cereus"]:
        sub = df_all[df_all["Species"] == sp]
        model = ols("OD570 ~ C(Concentration_ppm) * C(Contact_Time_min)", data=sub).fit()
        anova = sm.stats.anova_lm(model, typ=2)
        print(f"\n--- {sp} ---")
        print(anova.round(4))

    print("\n" + "=" * 72)
    print("INTERSPECIES t-TESTS AT OPTIMAL 200 ppm PAA (Biomass Reduction %)")
    print("=" * 72)
    pa = df_all[(df_all["Species"] == "Pseudomonas aeruginosa") & (df_all["Concentration_ppm"] == 200)]
    bc = df_all[(df_all["Species"] == "Bacillus cereus") & (df_all["Concentration_ppm"] == 200)]
    for t in [20, 30, 60]:
        v_pa = pa[pa["Contact_Time_min"] == t]["Biomass_Reduction_pct"].values
        v_bc = bc[bc["Contact_Time_min"] == t]["Biomass_Reduction_pct"].values
        t_stat, p_val = stats.ttest_ind(v_pa, v_bc)
        print(f"  200 ppm | {t:2d} min: PA = {np.mean(v_pa):.1f}% (±{np.std(v_pa, ddof=1):.1f}), "
              f"BC = {np.mean(v_bc):.1f}% (±{np.std(v_bc, ddof=1):.1f}), t = {t_stat:.2f}, p = {p_val:.4f}")


def main():
    print_statistical_report()
    print("\nGenerating publication figures...")
    fig1_biomass_od570.main()
    fig2_kinetics_heatmap.main()
    fig3_interspecies.main()
    print("\nAll figures saved to ./figures/ (PNG 300 DPI + PDF).")


if __name__ == "__main__":
    main()
