# MH370 Multi-Observable Bayesian Fusion & Identifiability Benchmark (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25163756.svg)](https://doi.org/10.5281/zenodo.25163756)

> **Policy Notice:** This archival open-science repository is under a **social embargo** (no X/social media promotion or external outreach). See [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

A pre-registered, strictly synthetic WGS84 clean-room benchmark evaluating **multi-observable Bayesian fusion and localization identifiability** along the Malaysia Airlines Flight 370 (MH370) 7th-arc corridor (`25°S–40°S`, exact WGS84 arc length `2,429.955 km`). Three independent Bayesian inference engines (**`GridExact`**, **`TemperedSMC`**, and **`RobustStudentT`**) are tested across **4,000 trials** spanning clean nominal, correlated-misspecification, 6–14σ single-observable corruption, and scrambled-observable null regimes.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Audit:** R2 **`VERDICT: ACCEPT`** (all three blocking R1 CLEAN_ROOM referee items and four non-blocking notes resolved, `15/15` pytest tests passing, full 4,000-trial fresh-clone bit-for-bit reproducibility verified across all 3 engines — see [`REFEREE_R1.md`](REFEREE_R1.md) and [`REFEREE_R2.md`](REFEREE_R2.md)).

---

## Headline Scientific Findings

1. **Non-Acoustic Observables + Negative Sonar Exclusion Cannot Localize to `<20 km`:**
   Across `1,000` clean nominal trials (`GridExact`), combining **`BTO+BFO+Fuel+Drift+Sonar`** yields **`170.81 km` RMSE** (`~170.8 km`), median error `112.43 km`, **`7.6%`** `<20 km` localization (`8.9%` MAP), and `15,748.6 km²` mean 90% HPD area (`0.897` HPD90 coverage). Negative sonar exclusion cannot break the along-arc degeneracy.
2. **Reaching `<20 km` Localization Requires Verified Two-Station Hydroacoustic Timing:**
   Adding two-station CTBTO hydroacoustic T-wave arrival timing and bearing (`HA01` + `HA08`) crosses the `<20 km` identifiability boundary:
   - **`BTO+Hydro`:** **`18.10 km` RMSE** (`18.099 km`), `72.8%` `<20 km` localization, `0.909` HPD90 coverage, `1,224.1 km²` HPD90 area.
   - **`All_6`:** **`18.08 km` RMSE** (`18.083 km`), `74.6%` `<20 km` localization, `0.897` HPD90 coverage, `1,171.9 km²` HPD90 area.
3. **`RobustStudentT` Preserves Calibration Under 6–14σ Single-Observable Corruption Where Gaussian Engines Collapse:**
   In Regime 3 (`All_6`, $N = 1,000$ trials with one observable corrupted by 6–14σ), Gaussian **`GridExact`** collapses to **`45.6%`** HPD90 coverage (`60.56 km` RMSE) and **`0.0%`** coverage on corrupted `Hydro` (`n = 200`) / `0.46%` on corrupted `BTO` (`n = 217`), with **`TemperedSMC`** matching (`46.1%` overall, `0.0%` on corrupted `Hydro`). Heavy-tailed **`RobustStudentT`** ($\nu = 3.0$) preserves **`93.9%`** HPD90 coverage overall (`51.93 km` RMSE; `87.5%` on corrupted `Hydro`, `93.6%` on corrupted `BTO`).
4. **Identifiability Boundary Is Invariant Under `|d_perp*| <= 45 km` vs `120 km` Support:**
   A `500`-trial sensitivity check (`GridExact`, Regime 1 Clean) confirms the `<20 km` boundary is invariant whether planted sites are restricted to `|d_perp*| <= 45 km` (as originally written in `FREEZE.md`) or drawn across the full `[-120, +120] km` inference prior (`BTO+BFO+Fuel+Drift+Sonar`: `160.13 km` vs `168.95 km`; `BTO+Hydro`: `18.17 km` vs `18.13 km`; `All_6`: `18.10 km` vs `17.99 km`).
5. **Scrambled-Observable Null Controls (`Regime 4`, $N = 1,000$):**
   False `<20 km` localization stays at **`≤ 0.5%`** across all three engines, with conflict detection achieving **`ROC-AUC = 0.9819`** ($\chi^2_{\min}$, `95.5%` TPR at 5% FPR) and **`0.9814–0.9830`** ($-\log Z$, `94.6%–95.2%` TPR at 5% FPR).

---

## Summary Tables

### 1. Identifiability Boundary (Regime 1 Clean, $N = 1,000$, `GridExact`)

| Ablation Subset | RMSE Mean (km) | Median Err (km) | $P(<20\text{ km})$ Mean / MAP | 90% HPD Cov | Mean 90% HPD Area ($\text{km}^2$) | Localizes `<20 km`? |
|---|---:|---:|---:|---:|---:|---|
| `BTO_only` | `715.811` | `654.957` | `0.9% / 0.7%` | `0.882` | `57,059.4` | No |
| `BTO+BFO` | `665.059` | `529.734` | `2.1% / 2.1%` | `0.898` | `54,472.2` | No |
| `BTO+BFO+Fuel` | `181.685` | `122.899` | `8.0% / 7.9%` | `0.896` | `17,538.7` | No |
| `BTO+BFO+Fuel+Drift` | `164.820` | `112.716` | `8.9% / 8.1%` | `0.899` | `16,243.4` | No |
| `BTO+BFO+Fuel+Drift+Sonar` | **`170.807`** | `112.431` | **`7.6% / 8.9%`** | `0.897` | `15,748.6` | No |
| `Hydro_only` | `23.016` | `15.426` | `63.8% / 62.8%` | `0.914` | `1,973.1` | Borderline |
| **`BTO+Hydro`** | **`18.099`** | `13.158` | **`72.8% / 72.1%`** | `0.909` | `1,224.1` | **Yes** |
| **`BTO+BFO+Fuel+Hydro`** | **`18.034`** | `13.078` | **`73.4% / 72.5%`** | `0.909` | `1,215.8` | **Yes** |
| **`All_no_Sonar`** | **`17.976`** | `12.959` | **`72.9% / 72.6%`** | `0.905` | `1,214.8` | **Yes** |
| **`All_6`** | **`18.083`** | `12.675` | **`74.6% / 73.6%`** | `0.897` | `1,171.9` | **Yes** |

### 2. Three-Engine Head-to-Head Across Regimes (`All_6`, $N = 1,000$ per regime)

| Regime | Engine | RMSE Mean (km) | RMSE MAP (km) | $P(<20\text{ km})$ Mean / MAP | 90% HPD Cov | Mean 90% HPD Area ($\text{km}^2$) |
|---|---|---:|---:|---:|---:|---:|
| **R1 Clean** | `GridExact` | `18.083` | `18.253` | `74.6% / 73.6%` | `0.897` | `1,171.9` |
| **R1 Clean** | `TemperedSMC` | `18.103` | `18.194` | `74.2% / 74.0%` | `0.906` | `1,148.6` |
| **R1 Clean** | `RobustStudentT` | `18.389` | `18.302` | `72.8% / 72.8%` | `0.975` | `2,010.9` |
| **R2 Misspec** | `GridExact` | `18.808` | `18.974` | `70.9% / 71.2%` | `0.852` | `1,174.7` |
| **R2 Misspec** | `TemperedSMC` | `18.809` | `18.918` | `71.6% / 71.8%` | `0.852` | `1,152.9` |
| **R2 Misspec** | `RobustStudentT` | `18.797` | `18.936` | `72.1% / 70.6%` | `0.954` | `2,065.2` |
| **R3 Corrupted** | `GridExact` | `60.561` | `60.925` | `35.2% / 34.4%` | `0.456` | `1,089.3` |
| **R3 Corrupted** | `TemperedSMC` | `60.552` | `60.884` | `35.2% / 34.8%` | `0.461` | `1,068.7` |
| **R3 Corrupted** | `RobustStudentT` | **`51.933`** | `64.517` | **`49.8% / 55.3%`** | **`0.939`** | `6,573.8` |

---

## Key Caveats & Limitations

See [`ASSUMPTIONS.md`](ASSUMPTIONS.md) for mathematical proofs and executable counterexamples and [`GRIEF.md`](GRIEF.md) for the full adversarial self-critique:
- **Strictly synthetic upper bound:** Forward surrogates for drift and SOFAR hydroacoustic propagation are idealized; subsets that fail to reach `<20 km` here will be at least as degenerate on real data, while `<20 km` requires physically valid, unoccluded, correctly associated two-station hydroacoustic arrivals.
- **Heavy-tail efficiency tax & MAP vulnerability:** On clean data (`Regime 1`, `All_6`), `RobustStudentT` inflates 90% HPD area by `+71.6%` (`2,010.9` vs `1,171.9 km²`), and under corrupted `Hydro` its pointwise MAP RMSE (`131.90 km`) is worse than Gaussian `GridExact` (`110.58 km`) even while its posterior mean (`99.16 km`) and HPD90 coverage (`87.5%` vs `0.0%`) remain intact.
- **Misspecification undercoverage:** Even `±1%` SOFAR sound-speed bias (`Regime 2`) drops Gaussian 90% HPD coverage to `0.852`.

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # Mathematical proofs & executable counterexamples
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Immutable pre-registration (untouched since commit 7e585c5)
├── GRIEF.md                        # Adversarial referee self-critique & R1->R2 disclosures
├── LAUNCH_FACTS.md                 # Verified R2 headline receipt & social embargo notice
├── LICENSE                         # CC-BY-4.0 license
├── REFEREE_R1.md                   # Blind CLEAN_ROOM R1 audit (MINOR REVISION)
├── REFEREE_R2.md                   # Blind CLEAN_ROOM R2 audit (VERDICT: ACCEPT)
├── STATUS.md                       # Full tables, sensitivity check, & verification log
├── pyproject.toml                  # Python dependencies & pytest configuration
├── results/
│   ├── assumptions_experiments.json
│   └── benchmark_summary.json      # Canonical 4,000-trial output (sha256: cc62978d...)
├── src/mh370_fusion/
│   ├── __init__.py
│   ├── assumptions_experiments.py  # Executable counterexamples for ASSUMPTIONS.md
│   ├── benchmark.py                # 4,000-trial 3-engine benchmark & ROC-AUC conflict detector
│   ├── engines.py                  # GridExact, TemperedSMC, and RobustStudentT engines
│   ├── geodesy.py                  # Exact WGS84 ellipsoid, Vincenty geodesics, 7th-arc corridor
│   └── observables.py              # Six forward physics models & trial generator
└── tests/
    ├── test_assumptions_and_repro.py
    └── test_physics_and_engines.py # 15 permanent pytest unit & regression tests
```

---

## Reproducing From Scratch

Requires Python `>= 3.10`, `numpy`, `scipy`, and `pytest` (declared in `pyproject.toml`).

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pytest

# 1. Run all 15 permanent unit, calibration, and regression tests
python -m pytest -v

# 2. Reproduce ASSUMPTIONS.md counterexamples (byte-for-byte match)
PYTHONPATH=src python -m mh370_fusion.assumptions_experiments

# 3. Reproduce full 4,000-trial 3-engine benchmark (exact SHA-256 match: cc62978ddf4ad16d5fefa49cbb4b4643daabc7463a3e0dad87c1abc46c2ea190)
PYTHONPATH=src python -m mh370_fusion.benchmark --n-per-regime 1000 --smc-particles 600 --workers 3 --out results/benchmark_summary.json
```

---

## License

Released under [CC-BY-4.0](LICENSE).

---

## Citation

```bibtex
@software{pinho_2026_mh370_multi_observable_fusion,
  author       = {Pinho, Ricardo},
  title        = {{Multi-Observable Bayesian Fusion and Identifiability Benchmark for MH370 7th-Arc Localization}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25163756},
  url          = {https://doi.org/10.5281/zenodo.25163756}
}
```
