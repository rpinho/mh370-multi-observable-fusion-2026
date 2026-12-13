# STATUS.md — MH370 Multi-Observable Bayesian Fusion & Identifiability Benchmark

**Updated:** 2026-12-13 UTC  
**Repository:** `mh370-multi-observable-fusion-2026`  
**Pre-Registration Commit (`FREEZE.md`):** `7e585c5` (committed before any benchmark execution)  
**Benchmark Run (M4, 4,000 trials):** `results/benchmark_summary.json` (`runtime_sec = 1315.19s`, `sha256 = cc62978ddf4ad16d5fefa49cbb4b4643daabc7463a3e0dad87c1abc46c2ea190`)  
**Pytest Suite:** 15/15 passing, 0 warnings  

---

## 1. Identifiability Boundary (Regime 1: Clean Nominal, $N = 1,000$, Engine A `GridExact`)

| Ablation Subset | RMSE Mean (km) | RMSE MAP (km) | Median Err Mean (km) | $P(<20\text{ km})$ Mean / MAP | 90% HPD Cov | Mean 90% HPD Area ($\text{km}^2$) | Localizes $<20\text{ km}$? |
|---|---:|---:|---:|---:|---:|---:|---|
| `BTO_only` | 715.811 | 1412.213 | 654.957 | 0.9% / 0.7% | 0.882 | 57,059.4 | No (full along-arc degeneracy) |
| `BTO+BFO` | 665.059 | 950.179 | 529.734 | 2.1% / 2.1% | 0.898 | 54,472.2 | No (nuisance-dominated) |
| `BTO+BFO+Fuel` | 181.685 | 190.990 | 122.899 | 8.0% / 7.9% | 0.896 | 17,538.7 | No (macro-corridor only) |
| `BTO+BFO+Fuel+Drift` | 164.820 | 172.157 | 112.716 | 8.9% / 8.1% | 0.899 | 16,243.4 | No |
| `BTO+BFO+Fuel+Drift+Sonar` | 170.807 | 177.040 | 112.431 | 7.6% / 8.9% | 0.897 | 15,748.6 | No (negative exclusion cannot break degeneracy) |
| `Hydro_only` | 23.016 | 23.434 | 15.426 | 63.8% / 62.8% | 0.914 | 1,973.1 | Borderline (~23 km RMSE) |
| **`BTO+Hydro`** | **18.099** | **18.244** | **13.158** | **72.8% / 72.1%** | **0.909** | **1,224.1** | **Yes (<20 km RMSE)** |
| **`BTO+BFO+Fuel+Hydro`** | **18.034** | **18.269** | **13.078** | **73.4% / 72.5%** | **0.909** | **1,215.8** | **Yes (<20 km RMSE)** |
| **`All_no_Sonar`** | **17.976** | **18.188** | **12.959** | **72.9% / 72.6%** | **0.905** | **1,214.8** | **Yes (<20 km RMSE)** |
| **`All_6`** | **18.083** | **18.253** | **12.675** | **74.6% / 73.6%** | **0.897** | **1,171.9** | **Yes (<20 km RMSE)** |

*Note:* Non-Sonar subsets in Table 1 are evaluated on `trials_clean_uncond` (seed `10001`, $N = 1,000$); Sonar-active subsets (`BTO+BFO+Fuel+Drift+Sonar`, `All_6`) are evaluated on `trials_clean_nondet` (seed `10501`, $N = 1,000$, conditioned on sonar non-detection) to preserve exact Bayes 90% HPD calibration (5,000 total trial objects generated across the 4-regime suite).

---

## 1b. `FREEZE.md` Cross-Arc Support Deviation & `|d_perp*| <= 45 km` Sensitivity Check (R3)

`FREEZE.md` (retained unedited) pre-registered planted sites within `|d_perp*| <= 45 km`, whereas the benchmark draws planted sites across the full `[-120, +120] km` inference prior (`37.4%` of unconditional and `28.6%` of sonar-non-detected clean trials lie within `|d_perp*| <= 45 km`) so that 90% HPD coverage is exactly Bayes-calibrated over the full corridor. A 500-trial sensitivity check (`GridExact`, Regime 1 Clean, seeds `10001` / `10501`) confirms the `<20 km` identifiability boundary is invariant (full table in `GRIEF.md` Section 6):
- `BTO+BFO+Fuel+Drift+Sonar`: RMSE Mean `160.130 km` (`<= 45 km`) vs `168.947 km` (`<= 120 km`); $P(<20\text{ km})$ `12.0%` vs `7.4%`; HPD90 cov `0.908` vs `0.902`.
- `BTO+Hydro`: RMSE Mean `18.169 km` (`<= 45 km`) vs `18.125 km` (`<= 120 km`); $P(<20\text{ km})$ `72.6%` vs `72.4%`; HPD90 cov `0.918` vs `0.918`.
- `All_6`: RMSE Mean `18.095 km` (`<= 45 km`) vs `17.989 km` (`<= 120 km`); $P(<20\text{ km})$ `74.2%` vs `75.6%`; HPD90 cov `0.908` vs `0.922`.

---

## 2. Three-Engine Head-to-Head Across Regimes (`All_6`, $N = 1,000$ per regime)

| Regime | Engine | RMSE Mean (km) | RMSE MAP (km) | Median Mean / MAP (km) | $P(<20\text{ km})$ Mean / MAP | 90% HPD Cov | Mean 90% HPD Area ($\text{km}^2$) |
|---|---|---:|---:|---:|---:|---:|---:|
| **R1 Clean** | `GridExact` | 18.083 | 18.253 | 12.675 / 12.953 | 74.6% / 73.6% | 0.897 | 1,171.9 |
| **R1 Clean** | `TemperedSMC` | 18.103 | 18.194 | 12.805 / 12.765 | 74.2% / 74.0% | 0.906 | 1,148.6 |
| **R1 Clean** | `RobustStudentT` | 18.389 | 18.302 | 12.698 / 12.895 | 72.8% / 72.8% | 0.975 | 2,010.9 |
| **R2 Misspec** | `GridExact` | 18.808 | 18.974 | 13.393 / 13.309 | 70.9% / 71.2% | 0.852 | 1,174.7 |
| **R2 Misspec** | `TemperedSMC` | 18.809 | 18.918 | 13.303 / 13.470 | 71.6% / 71.8% | 0.852 | 1,152.9 |
| **R2 Misspec** | `RobustStudentT` | 18.797 | 18.936 | 13.845 / 13.511 | 72.1% / 70.6% | 0.954 | 2,065.2 |
| **R3 Corrupted** | `GridExact` | 60.561 | 60.925 | 29.616 / 30.510 | 35.2% / 34.4% | 0.456 | 1,089.3 |
| **R3 Corrupted** | `TemperedSMC` | 60.552 | 60.884 | 30.139 / 30.140 | 35.2% / 34.8% | 0.461 | 1,068.7 |
| **R3 Corrupted** | `RobustStudentT` | **51.933** | 64.517 | **20.037 / 17.548** | **49.8% / 55.3%** | **0.939** | 6,573.8 |

*`TemperedSMC` `frac_multimodal` alignment (R1 fix):* `0.000` on all sharp subsets (`BTO+Hydro`, `All_no_Sonar`, `All_6` across Regimes 1–4, matching `GridExact = 0.000`), and `0.032` / `0.036` on `BTO+BFO+Fuel+Drift+Sonar` (R1 / R2, aligning with `GridExact` `0.018` / `0.024`).

---

## 3. Single-Observable Corruption Breakdown (Regime 3, `All_6`, $N = 1,000$)

| Corrupted Observable ($n$) | `GridExact` RMSE Mean / HPD90 Cov | `TemperedSMC` RMSE Mean / HPD90 Cov | `RobustStudentT` RMSE Mean / MAP / HPD90 Cov |
|---|---:|---:|---:|
| `BTO` ($n=217$) | 63.745 km / 0.0046 | 63.753 km / 0.0092 | **48.907 / 46.356 km / 0.9355** |
| `BFO` ($n=207$) | 21.509 km / 0.8502 | 21.468 km / 0.8647 | **17.887 / 18.297 km / 0.9807** |
| `Fuel` ($n=202$) | 31.134 km / 0.6436 | 31.110 km / 0.6436 | **19.912 / 19.875 km / 0.9604** |
| `Drift` ($n=174$) | 20.312 km / 0.8563 | 20.296 km / 0.8621 | **19.338 / 19.709 km / 0.9425** |
| `Hydro` ($n=200$) | 110.057 km / 0.0000 | 110.044 km / 0.0000 | **99.161 / 131.898 km / 0.8750** |

---

## 4. Scrambled-Observable Null Controls (Regime 4, `All_6`, $N = 1,000$)

| Engine | False $P(<20\text{ km})$ Mean / MAP | Conflict $\chi^2_{\min}$ ROC-AUC (TPR@5%FPR) | Conflict $-\log Z$ ROC-AUC (TPR@5%FPR) |
|---|---:|---:|---:|
| `GridExact` | 0.5% / 0.5% | **0.9819 (95.5%)** | **0.9829 (95.1%)** |
| `TemperedSMC` | 0.5% / 0.4% | **0.9819 (95.5%)** | **0.9830 (95.2%)** |
| `RobustStudentT` | 0.4% / 0.5% | **0.9819 (95.5%)** | **0.9814 (94.6%)** |

---

## 5. Fresh-Clone Reproducibility Verification
- **Status:** **PASS (BIT-FOR-BIT EXACT MATCH ACROSS ALL 3 ENGINES)**
- Clean `git clone` of `45bebd1` into an isolated fresh clone directory:
  - `pytest`: **15/15 passed** (0 warnings; `6.11s` local M5 / `28.83s` M4).
  - `assumptions_experiments.py`: **byte-for-byte identical** (`git diff --exit-code results/assumptions_experiments.json` exit 0).
  - Full 4,000-trial 3-engine rerun (`GridExact`, `TemperedSMC`, `RobustStudentT`, `--n-per-regime 1000 --smc-particles 600 --workers 3`, `runtime_sec = 1159.92s`): **exact dictionary equality (`==`)** across every key/value (excluding `runtime_sec`) and identical `determinism_sha256 = cc62978ddf4ad16d5fefa49cbb4b4643daabc7463a3e0dad87c1abc46c2ea190` against committed `results/benchmark_summary.json`.
  - Temporary clone and bundle files cleaned up after verification.
