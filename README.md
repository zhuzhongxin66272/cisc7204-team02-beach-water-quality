# Rainstorm Recovery of *E. coli* Levels at Six Hong Kong Beaches (2021–2025)

> **Personal copy for my Data Science Portfolio (CISC7204 – BUILD YOUR GITHUB DS PORTFOLIO).**
> This repository is ZHU ZHONGXIN (MC66272)'s personal snapshot of the Class K Team 02 semester
> project, registered to my GitHub account for portfolio presentation and reproducibility checks.
> The original team repository is: https://github.com/IOIIAN/cisc7204-team02-beach-water-quality
>
> **My role in this project (W5):** team coordination, meeting minutes, work-plan tracking, and
> the **data-provenance audit + reproduction verification** — I built and ran the zero-dependency
> verifier `src/verify_reproduction.py`, which confirms all **11/11 raw-file SHA-256 checksums**
> against the official EPD/HKO snapshots and re-derives the headline results
> (7,874 raw rows → 1,157 six-beach samples → 254 pairs / 233 scorable / 174 recovered / 59 censored,
> log-rank *χ*² = 1.321, *p* = 0.933) from a clean environment. Analysis/modelling and figure code were
> authored by the team developers; my contribution is provenance, verification and coordination.
>
> **Individual technical demo (≤5 min):**
> https://zhuzhongxin66272.github.io/cisc7204-classk-team02-demo/cisc7204-Class_K-Team_02-MC66272-Demo.mp4
> **My portfolio site:** https://zhuzhongxin66272.github.io/data-science-portfolio/

**Course:** CISC7204 — Data Science and Data Visualization (2026/2027, Semester 1)  
**Class & Team:** Class K, Team 02  
**Team Members:** ZHU ZHONGXIN (MC66272), DENG YI (MC66292), LEONG IOI IAN (MC65358), HUANG YIHAN (MC65824), WANG YINUO (MC66449), ZHONG WANQI (MC66053)  
**Public GitHub Repository:** https://github.com/IOIIAN/cisc7204-team02-beach-water-quality  
**Team Project Demo Video URL:** https://drive.google.com/file/d/10KJfMl-FrKqG5dS_uL_aNd8Tmm0bz5io/view?usp=sharing

---

## 1. Project Overview & Research Question

This project investigates how quickly coastal water quality returns to beach-specific pre-storm levels after heavy rain events across six Hong Kong beaches (**Butterfly Beach, Golden Beach, Repulse Bay Beach, Shek O Beach, Clear Water Bay First Beach, and Silver Mine Bay Beach**) from **2021 to 2025**.

- **Main Question (Q1):** Which of the six beaches takes the longest to return to its pre-event *E. coli* baseline after a rainstorm episode, accounting for right-censoring?
- **Robustness (Q3):** Does the slowest-beach ranking hold across alternative rainfall thresholds (30 vs. 50 mm), recovery cutoffs (100%, 120%, 150%), and storm-merging rules (no merge vs. ≤ 7-day merge)?
- **Key Finding:** Across **1,157 official EPD water samples** and **4 HKO daily rainfall proxy stations**, we identified **254 candidate beach–event pairs**, of which **233 were scorable** (**174 recovered**, **59 right-censored**, 19 lacked a 3-sample baseline, 2 lacked post-event follow-up). **Golden Beach** had the longest Kaplan–Meier median recovery time (**12 days**), and **Silver Mine Bay** had the shortest (**7 days**), but the multi-beach log-rank test showed **no statistically significant difference** across the six beaches (*χ*²(5) = 1.321, *p* = 0.933), and the slowest beach shifted to **Shek O (13 days)** under the 50 mm rainfall rule.

> **Ethics & Interpretation Note:** This work is a research comparison of routine monitoring records and measures time to the *first qualifying official sample*, not exact biological recovery. Official swimming advice is governed solely by EPD and HKO announcements.

---

## 2. Archive Structure

```text
cisc7204-Class_K-Team_02-FinalProjectArchive/
├── README.md                                          # Project overview, setup, and reproduction guide
├── CODEBOOK.md                                        # Field dictionary, units, missing codes, and event rules
├── requirements.txt                                   # Python dependencies
├── data/
│   ├── source_manifest.csv                            # File sizes and SHA-256 checksums for raw snapshots
│   ├── raw/
│   │   ├── epd_2021.csv ... epd_2025.csv              # Five official annual EPD beach water-quality CSVs (7,874 rows, 43 beaches)
│   │   ├── CISC7204_EPD_beach_2021_2025_combined.csv  # Combined official EPD snapshot used by analysis.py
│   │   ├── daily_PEN_RF_ALL.csv                       # HKO Peng Chau station daily rainfall (Islands / Silver Mine Bay)
│   │   ├── daily_JKB_RF_ALL.csv                       # HKO Tseung Kwan O station daily rainfall (Sai Kung / Clear Water Bay 1st)
│   │   ├── daily_SKW_RF_ALL.csv                       # HKO Shau Kei Wan station daily rainfall (Southern / Repulse Bay & Shek O)
│   │   ├── daily_TU1_RF_ALL.csv                       # HKO Tuen Mun station daily rainfall (Tuen Mun / Butterfly & Golden)
│   │   └── rainstorm_warnings_2021_20251.csv          # HKO rainstorm warning signal history (context check)
│   └── processed/
│       ├── events_30mm_120pct_gap7.csv                # Scored beach–event table (254 candidate pairs)
│       └── sensitivity_grid.csv                       # 5-setting Kaplan–Meier median sensitivity matrix
├── src/
│   ├── analysis.py                                    # Main survival analysis & sensitivity pipeline (lifelines)
│   ├── figures.py                                     # Publication figure generator (Shek O case, KM curves, sensitivity heatmap)
│   └── verify_reproduction.py                         # Zero-dependency standard-library verifier for raw-to-summary checks
├── notebooks/
│   └── CISC7204_ClassK_Team02_Final_Analysis.ipynb    # Master Jupyter Notebook with full workflow & Alberto Cairo 5-dimension review
├── visualizations/
│   ├── fig1_annual_ecoli.jpg                          # Annual geometric mean E. coli (2021–2025)
│   ├── fig3_shek_o_worked_example.jpg                 # Shek O worked example (8–9 Oct 2023 storm)
│   ├── fig4_km_medians_comparison.png                 # Observed vs. Kaplan–Meier median recovery days
│   └── fig5_sensitivity_heatmap.png                   # KM median sensitivity grid across 5 rule specifications
└── outputs/
    └── recomputed_summary.json                        # Verified summary metrics reproduced from data/raw/
```

---

## 3. Data Sources & Usage Conditions

1. **Environmental Protection Department (EPD) — Historical Beach Water Quality Data (2021–2025):**  
   https://data.gov.hk/en-data/dataset/hk-epd-beachteam-beach-historical-data-en  
   Retrieved November 3, 2026. Public HKSAR Government open data; preserved unchanged in `data/raw/`.
2. **Hong Kong Observatory (HKO) — Daily Total Rainfall (Stations PEN, JKB, SKW, TU1):**  
   https://data.gov.hk/en-data/dataset/hk-hko-rss-daily-total-rainfall  
   Retrieved November 3, 2026. Public HKSAR Government open data.
3. **Hong Kong Observatory (HKO) — Rainstorm Warnings/Signals Database:**  
   https://www.hko.gov.hk/en/wxinfo/climat/warndb/warndba.shtml  
   Used as external storm-context verification.

No personal or sensitive data are included in any dataset.

---

## 4. Installation & Reproduction Guide

### Environment Setup
Tested with **Python 3.11–3.13** (Anaconda or standard `venv`):

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
```

### Option A — Quick Zero-Dependency Data Audit (Standard Library Only)
From the archive root directory:

```bash
python src/verify_reproduction.py
```

### Option B — Full Pipeline & Figures (`lifelines` + `matplotlib`)
From the archive root directory:

```bash
python src/analysis.py data/raw outputs 30 1.2 7
python src/analysis.py data/raw outputs 30 1.2 1
python src/analysis.py data/raw outputs 50 1.2 7
python src/analysis.py data/raw outputs 30 1.0 7
python src/analysis.py data/raw outputs 30 1.5 7
python src/figures.py data/raw outputs visualizations
```

### Option C — Interactive Jupyter Notebook
```bash
jupyter notebook notebooks/CISC7204_ClassK_Team02_Final_Analysis.ipynb
```
Select **Kernel → Restart & Run All** to execute all audit, survival-analysis, sensitivity, and visualization cells sequentially.

---

## 5. Scope Notes (Completed vs. Planned Extensions)

- **Completed & Verified:** Official 5-year EPD/HKO data audit (7,874 total / 1,157 six-beach samples), event scoring (254 pairs, 233 scorable), Kaplan–Meier estimation, multi-beach log-rank test (*p* = 0.933), sensitivity grid, static visualizations, and Alberto Cairo five-dimension visual design review.
- **Incomplete / Future Extensions (honestly noted in Report & PPT):** Cox proportional hazards regression (Q2), full 43-beach event modeling (Q4), and interactive Folium/Dash web dashboard.
