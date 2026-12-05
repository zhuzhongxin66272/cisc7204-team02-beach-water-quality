# Codebook & Operational Rules — CISC7204 Class K, Team 02

## 1. Raw Input Variables

| Source | Field | Type / Unit | Missing / Special Codes & Cleaning Rule |
| :--- | :--- | :--- | :--- |
| EPD CSV (`epd_2021..2025.csv`) | `Beach` | String | Trim leading/trailing spaces (e.g., `"Anglers' Beach "`); retain official EPD spelling. |
| EPD CSV | `Sample Date` | Date (`DD/MM/YYYY`) | Parsed to ISO `YYYY-MM-DD`; one row per official sample; no synthetic interpolation. |
| EPD CSV | `E. coli` | Numeric (`CFU/100 mL`) | Values `< 1` capped at `1` prior to log-transformation for geometric-mean baseline. |
| HKO CSV (`daily_<ST>_RF_ALL.csv`) | `Year`, `Month`, `Day` | Integer | Combined into calendar date (`2020-12-01` to `2025-12-31`). |
| HKO CSV | `Value` (`rain_mm`) | Numeric (`mm/day`) | `"Tr"` (trace) decoded as `0.05 mm`; `"***"` kept as `NaN` (unavailable) and audited (PEN: 0, JKB: 7, SKW: 10, TU1: 15 unavailable days in 2021–2025). |
| HKO CSV | `Completeness` | Code (`C` / `#`) | `C` = complete day, `#` = incomplete day; retained as flag rather than silently dropped. |

## 2. Beach-to-HKO Station Mapping

| Study Beach | District | HKO Proxy Station | Station Code |
| :--- | :--- | :--- | :--- |
| Butterfly Beach | Tuen Mun | Tuen Mun Children and Juvenile Home | `TU1` |
| Golden Beach | Tuen Mun | Tuen Mun Children and Juvenile Home | `TU1` |
| Repulse Bay Beach | Southern | Shau Kei Wan | `SKW` |
| Shek O Beach | Southern | Shau Kei Wan | `SKW` |
| Clear Water Bay First Beach | Sai Kung | Tseung Kwan O | `JKB` |
| Silver Mine Bay Beach | Islands | Peng Chau | `PEN` |

## 3. Derived Event & Outcome Fields (`data/processed/events_30mm_120pct_gap7.csv`)

| Field | Unit / Values | Operational Definition |
| :--- | :--- | :--- |
| `beach`, `station` | String | Study beach name and assigned HKO proxy station code. |
| `start`, `end` | `YYYY-MM-DD` | First and last qualifying rain dates (`rain_mm >= 30 mm`; successive qualifying days separated by `<= 7` calendar days merged into one episode). |
| `peak_mm`, `total_mm` | `mm` | Maximum single-day and cumulative qualifying-day rainfall in the episode. |
| `n_base`, `baseline` | Count / `CFU/100 mL` | Geometric mean of the 3 latest official samples strictly before `start` within a 30-day lookback window (`n_base == 3` required). |
| `first_post_ecoli`, `first_post_days`, `first_post_ratio` | `CFU/100 mL`, days, ratio | First official sample strictly after `end`, within 30 days, and strictly before the next storm `start`. |
| `status` | `recovered`, `censored`, `no_baseline`, `no_post_sample` | `recovered` if a qualifying post-event sample satisfies `ecoli <= 1.20 * baseline`; `censored` if no qualifying sample occurs before day 30 or next storm start. |
| `days`, `event` | Integer days / `1` or `0` | Elapsed days from `end` to first qualifying sample (`event = 1`) or last eligible sample (`event = 0`). |

## 4. Sensitivity Specifications (`data/processed/sensitivity_grid.csv`)

| Setting Column | Rainfall Cutoff | Recovery Cutoff | Storm Merge Gap |
| :--- | :--- | :--- | :--- |
| `30 mm, 120%, no merge` | 30 mm | 120% of baseline | Consecutive days only (`gap = 1`) |
| `30 mm, 120% (main)` | 30 mm | 120% of baseline | Up to 7 days (`gap = 7`) |
| `50 mm, 120%` | 50 mm | 120% of baseline | Up to 7 days (`gap = 7`) |
| `30 mm, 100%` | 30 mm | 100% of baseline | Up to 7 days (`gap = 7`) |
| `30 mm, 150%` | 30 mm | 150% of baseline | Up to 7 days (`gap = 7`) |
