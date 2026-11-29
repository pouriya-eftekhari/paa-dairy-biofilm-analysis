# Peracetic Acid (PAA) Efficacy Against *Pseudomonas aeruginosa* and *Bacillus cereus* Biofilms

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24664000.svg)](https://doi.org/10.5281/zenodo.24664000)

This repository contains the cleaned optical density ($\mathrm{OD}_{570}$) dataset, statistical verification pipeline, and publication-quality Python visualization scripts accompanying the manuscript:

> **Evaluation of Peracetic Acid Efficacy Against *Pseudomonas aeruginosa* and *Bacillus cereus* Biofilms in Laboratory Conditions Relevant to Dairy Sanitation**  
> Maryam Mobarak Qamsari, Pouriya Eftekhari, Esmaeil Khatami Moghaddam, Mojtaba Asgharnezhad, and Booteh Nasrolahpour

**Code & Repository Authorship:** Pouriya Eftekhari (Lead Developer & Maintainer), Maryam Mobarak Qamsari, Esmaeil Khatami Moghaddam, Mojtaba Asgharnezhad, and Booteh Nasrolahpour.

## Overview

Pre-formed static biofilms of *Pseudomonas aeruginosa* PTCC 1430 (24 h) and *Bacillus cereus* PTCC 1015 (48 h) were exposed at 25 °C to freshly prepared 15% peracetic acid (PAA) working solutions at **100, 200, and 400 ppm** for **20, 30, and 60 min** (structured around the routine 200 ppm / 30 min CIP sanitization protocol of Gela Dairy Company). Remaining biofilm biomass was quantified via crystal violet staining ($\mathrm{OD}_{570}$, $n = 3$ replicates per treatment).

### Key Findings
- **Optimal baseline concentration:** **200 ppm PAA** achieved maximum biomass reductions of **66.7% ± 0.6%** (*B. cereus*) and **55.3% ± 18.3%** (*P. aeruginosa*) at 60 min, with most *B. cereus* removal already attained by 30 min (58.0% ± 2.0%).
- **Diminishing returns at 400 ppm:** Doubling concentration from 200 to 400 ppm yielded no statistically significant additional biomass reduction for either organism (*p* > 0.05).
- **Interspecies susceptibility:** *B. cereus* was consistently more susceptible than *P. aeruginosa* across all nine treatments ($\Delta = +5.5\%$ to $+29.4\%$), with significant differences at 200 ppm after 20 min (*p* = 0.012) and 30 min (*p* = 0.027).

## Repository Structure

```text
paa-dairy-biofilm-analysis/
├── data/
│   ├── biofilm_od570_clean.csv      # Machine-readable tidy dataset (54 replicate rows)
│   └── biofilm_od570_clean.xlsx     # Styled Excel workbook (Raw_Replicates, Controls_and_Blanks, Summary_Stats)
├── scripts/
│   ├── run_all.py                   # Master script: prints ANOVA/t-test report and generates all figures
│   ├── fig1_biomass_od570.py        # Figure 1: Remaining biomass (OD570) + replicates + ANOVA + within-time Tukey brackets
│   ├── fig2_kinetics_heatmap.py     # Figure 2: Reduction kinetics (mean ± SD) + dose–time heatmaps
│   └── fig3_interspecies.py         # Figure 3: 200 ppm interspecies t-tests + 9-condition dumbbell plot
├── figures/                         # Output directory for 300 DPI PNG and vector PDF figures
├── CITATION.cff                     # Machine-readable citation metadata (GitHub & Zenodo compatible)
├── LICENSE                          # MIT License (code); dataset licensed under CC BY 4.0
└── requirements.txt                 # Python dependencies
```

## Reproducing the Analysis and Figures

1. Clone or download this repository and install the required Python packages (Python ≥ 3.9):
   ```bash
   pip install -r requirements.txt
   ```
2. Run the master script to print the full Two-way ANOVA and *t*-test verification report and regenerate Figures 1–3 in `./figures/`:
   ```bash
   python scripts/run_all.py
   ```
3. Alternatively, execute any individual figure script directly:
   ```bash
   python scripts/fig1_biomass_od570.py
   python scripts/fig2_kinetics_heatmap.py
   python scripts/fig3_interspecies.py
   ```

## Changelog

- **v1.0.1 (2026-11-30):** Added within-time pairwise Tukey's HSD significance brackets (`*`, `**`, `***`, `ns`) directly above treatment bars in Figure 1 (`scripts/fig1_biomass_od570.py` and `figures/Fig1_Biofilm_Biomass_OD570.*`) and activated Zenodo DOI badge.
- **v1.0.0 (2026-11-29):** Initial publication release with cleaned OD570 dataset, statistical verification pipeline, and Figures 1–3.

## Citation

- **To cite the analysis code / repository:** Use the **"Cite this repository"** button on GitHub (powered by `CITATION.cff`, with Pouriya Eftekhari as lead software author) or cite the Zenodo archive DOI: `10.5281/zenodo.24661103`.
- **To cite the scientific study:** Please cite the accompanying manuscript (*Mobarak Qamsari, Eftekhari, Khatami Moghaddam, Asgharnezhad, & Nasrolahpour, 2026*).

## License

- **Analysis scripts:** Licensed under the [MIT License](LICENSE).
- **Experimental dataset (`data/`):** Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
