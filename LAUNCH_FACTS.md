# LAUNCH_FACTS.md — MH370 Multi-Observable Bayesian Fusion & Identifiability Benchmark (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-multi-observable-fusion-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25163756 (Concept DOI: `10.5281/zenodo.25163755`; Record: https://zenodo.org/records/25163756)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R2 `VERDICT: ACCEPT` (all 3 blocking R1 CLEAN_ROOM referee items + 4 non-blocking notes resolved, `15/15` pytest passed, bit-for-bit fresh-clone reproducibility verified across all 3 engines — see `REFEREE_R1.md` and `REFEREE_R2.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed untouched since initial pre-registration (`7e585c5`); R2 audited commit `0fb8443`.
- **Canonical Determinism SHA-256 (`results/benchmark_summary.json`):** `cc62978ddf4ad16d5fefa49cbb4b4643daabc7463a3e0dad87c1abc46c2ea190`.

## Verified R2 Headline Numbers (Bit-for-Bit Reproduced)

### 1. Study Design (Strictly Synthetic WGS84 Clean-Room Benchmark)
- **Domain:** Exact WGS84 7th-arc corridor (`25°S–40°S`, arc length `2,429.955 km`, cross-arc support `[-120, +120] km`). No real MH370 target data were scored.
- **Six Forward Physics Observables:** Inmarsat BTO, Inmarsat BFO, Fuel/Endurance range, Oceanographic Debris Drift, Negative Sonar Search Exclusion, and Two-Station CTBTO Hydroacoustic T-wave arrival timing & bearing (HA01 + HA08).
- **Three Independent Inference Engines:** Engine A `GridExact`, Engine B `TemperedSMC`, Engine C `RobustStudentT` ($\nu = 3.0$).
- **4,000-Trial Benchmark Suite** (`1,000` trials per regime across 4 regimes; 5,000 total trial objects including separate sonar-conditioned clean draw for exact Bayes calibration):
  - Regime 1: Clean Nominal (`trials_clean_uncond` seed `10001` & `trials_clean_nondet` seed `10501`).
  - Regime 2: Correlated Misspecification (`rho = 0.75` $t_4$ wind, `±0.015 km/s` SOFAR speed bias, `±45 d` drift bias, `eta_true = 0.65`).
  - Regime 3: Single-Observable 6–14σ Corruption (`BTO`, `BFO`, `Fuel`, `Drift`, or `Hydro`).
  - Regime 4: Scrambled-Observable Null Controls.

### 2. Identifiability Boundary (Regime 1 Clean, `GridExact`, $N = 1,000$)
- **`BTO_only`:** RMSE Mean `715.811 km`, $P(<20\text{ km}) = 0.9\%$, HPD90 cov `0.882` (full along-arc degeneracy).
- **`BTO+BFO`:** RMSE Mean `665.059 km`, $P(<20\text{ km}) = 2.1\%$, HPD90 cov `0.898` (nuisance-dominated).
- **`BTO+BFO+Fuel`:** RMSE Mean `181.685 km`, $P(<20\text{ km}) = 8.0\%$, HPD90 cov `0.896`.
- **`BTO+BFO+Fuel+Drift`:** RMSE Mean `164.820 km`, $P(<20\text{ km}) = 8.9\%$, HPD90 cov `0.899`.
- **`BTO+BFO+Fuel+Drift+Sonar`:** RMSE Mean **`170.807 km`** (`~170.8 km`), $P(<20\text{ km}) = \mathbf{7.6\%}$ (MAP `8.9%`), HPD90 cov `0.897`, HPD90 area `15,748.6 km²`. Proves that non-acoustic observables plus negative sonar exclusion alone **cannot** localize to `<20 km`.
- **`Hydro_only`:** RMSE Mean `23.016 km`, $P(<20\text{ km}) = 63.8\%$, HPD90 cov `0.914` (borderline).
- **`BTO+Hydro`:** RMSE Mean **`18.099 km`** (`18.1 km`), $P(<20\text{ km}) = \mathbf{72.8\%}$, HPD90 cov `0.909`, HPD90 area `1,224.1 km²`.
- **`All_6`:** RMSE Mean **`18.083 km`** (`18.1 km`), $P(<20\text{ km}) = \mathbf{74.6\%}$, HPD90 cov `0.897`, HPD90 area `1,171.9 km²`.
- **`|d_perp*| <= 45 km` vs `120 km` Sensitivity Check ($N = 500$, `GridExact`):** `<20 km` identifiability boundary is completely invariant:
  - `BTO+BFO+Fuel+Drift+Sonar`: `160.130 km` (`<= 45 km`) vs `168.947 km` (`<= 120 km`); $P(<20\text{ km})$ `12.0%` vs `7.4%`.
  - `BTO+Hydro`: `18.169 km` (`<= 45 km`) vs `18.125 km` (`<= 120 km`); $P(<20\text{ km})$ `72.6%` vs `72.4%`.
  - `All_6`: `18.095 km` (`<= 45 km`) vs `17.989 km` (`<= 120 km`); $P(<20\text{ km})$ `74.2%` vs `75.6%`.

### 3. Robustness Under 6–14σ Single-Observable Corruption (Regime 3, `All_6`, $N = 1,000$)
- **`GridExact` (Gaussian):** RMSE Mean `60.561 km`, HPD90 cov **`45.6%`** (`0.456`); collapses to **`0.0%`** (`0.0000`) under corrupted `Hydro` (`n=200`) and `0.46%` (`0.0046`) under corrupted `BTO` (`n=217`).
- **`TemperedSMC` (Gaussian):** RMSE Mean `60.552 km`, HPD90 cov **`46.1%`** (`0.461`); `0.0%` under corrupted `Hydro`.
- **`RobustStudentT` ($\nu = 3.0$):** RMSE Mean **`51.933 km`**, HPD90 cov **`93.9%`** (`0.939`) overall (`87.5%` under corrupted `Hydro`, `93.55%` under corrupted `BTO`). Caveat: inflates clean Regime 1 HPD90 area by `+71.6%` (`2,010.9` vs `1,171.9 km²`) and its pointwise MAP fails under corrupted `Hydro` (`131.90 km` vs `99.16 km` posterior mean).

### 4. Misspecification & Scrambled-Observable Null Controls (`All_6`, $N = 1,000$)
- **Regime 2 (Misspecified):** Gaussian engines undercover (`0.852` vs nominal `0.900`); `RobustStudentT` remains safely calibrated (`0.954`).
- **Regime 4 (Scrambled Nulls):** False $P(<20\text{ km}) \le 0.5\%$ across all 3 engines; conflict detection ROC-AUC **`0.9819`** ($\chi^2_{\min}$, TPR@5%FPR `95.5%`) and **`0.9814–0.9830`** ($-\log Z$, TPR@5%FPR `94.6%–95.2%`).
