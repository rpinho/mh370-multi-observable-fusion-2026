# GRIEF.md — Adversarial Referee Critique & Disclosures

Written as the harshest possible referee attacking our own benchmark (`mh370_multi_observable_fusion`).

---

## 1. Idealized Forward Surrogates vs Real-World Indian Ocean Physics
- **Critique:** The forward models for Oceanographic Drift (smooth linear functions of release latitude $\phi$) and Hydroacoustic T-waves (uniform SOFAR sound speed $c_{\text{eff}} = 1.480\text{ km/s}$ with Gaussian bearing/TDOA errors) are smooth parametric surrogates. Real Southern Indian Ocean drift exhibits non-monotonic mesoscale eddy trapping, beaching-observer reporting bias, and windage/stokes-drift uncertainty across heterogeneous debris types. Real CTBTO hydroacoustic signals suffer from bathymetric occlusion (e.g., Broken Ridge, Ninetyeast Ridge), multi-path arrivals, and event-association ambiguity (whether a detected transient is the crash at all).
- **Impact:** The synthetic benchmark represents an *upper bound* on real-world localization accuracy. Any subset that fails to reach `<20 km` here (`BTO+BFO+Fuel+Drift+Sonar` at `170.81 km` RMSE) will be *at least* as degenerate on real data; conversely, `BTO+Hydro` (`18.10 km` RMSE) achieves `<20 km` *only* if two-station TDOA ($\sigma_{\Delta t} = 8\text{ s}$) and high-accuracy HA01 bearing ($\sigma_\alpha = 0.6^\circ$) are physically valid and correctly associated.

## 2. Sensitivity of the `<20 km` Threshold to Hydroacoustic Geometry
- **Critique:** The `<20 km` localization result (`18.10 km` RMSE for `BTO+Hydro`, `18.08 km` for `All_6`) hinges entirely on two-station hydroacoustic precision. If HA08 is blocked or unassociated (leaving only single-station HA01 bearing with $\sigma_\alpha \ge 1.5^\circ$ and unknown impact time $t_0$), cross-bearing uncertainty at 1,800 km range exceeds $47\text{ km}$, pushing RMSE well above 20 km.
- **Disclosure:** Our ablation proves that *without* verified two-station hydroacoustic constraints (or an equivalent ~15 km along-arc observable), NO combination of BTO, BFO, Fuel, Drift, and negative Sonar exclusion localizes a crash site to `<20 km` (best non-acoustic RMSE = `164.82 km`, `P(<20 km) = 8.9%`).

## 3. Heavy-Tail Efficiency Tax & Spike-vs-Mass MAP Failure in Engine C (`RobustStudentT`)
- **Critique:** Engine C (`RobustStudentT`, $\nu = 3.0$) is NOT a free lunch:
  1. **Clean-data sharpness penalty:** Under clean Regime 1 (`All_6`), Engine C inflates 90% HPD area by **+71.6%** (`2,010.9 km²` vs `1,171.9 km²` for `GridExact`) and overcovers (`0.975` vs nominal `0.900`).
  2. **MAP vulnerability under high-precision sensor corruption:** When `Hydro` is corrupted by $6\sigma$–$14\sigma$ (`Regime 3`, $n = 200$), `RobustStudentT` **MAP RMSE is `131.90 km`** — *worse* than Gaussian `GridExact` (`110.58 km`)! Only its **posterior mean (`99.16 km`)** and **90% HPD coverage (`0.875` vs Gaussian `0.000`)** survive. Any analyst using Engine C's pointwise MAP instead of posterior mass/HPD regions will still be fooled by a corrupted high-precision sensor.

## 4. Regime 2 Misspecification Coverage Drop (`0.852` vs `0.900`)
- **Critique:** Under moderate correlated misspecification (`Regime 2`: $\rho=0.75$ $t_4$ wind, $\pm 0.015\text{ km/s}$ SOFAR sound-speed bias, $\pm 45\text{ d}$ drift bias, $\eta_{\text{true}} = 0.65$), BOTH Gaussian engines (`GridExact` and `TemperedSMC`) undercover (`0.852` vs nominal `0.900` on `All_6`). This proves that even small unmodeled SOFAR speed errors ($\sim 1\%$) visibly degrade Gaussian credible-region calibration on sharp posteriors, while `RobustStudentT` remains safely calibrated (`0.954`).

## 5. Bug Disclosures & Permanent Regression Fixes
- **`_count_1d_modes` in `TemperedSMC` (R1):** In the initial 4,000-trial M4 run (`sha256=33c859fe9464a59252812fa67b7d4cea076cfdea6a57e56d2dc6ebab5a477ec7`), `_count_1d_modes` called `np.histogram(s_vals, bins=40)` without fixing `range=(0.0, arc_length_km)`. For `GridExact`, `s_vals` always spanned `[0, 2430 km]`, whereas for `TemperedSMC`, `s_vals` spanned only the narrow particle cloud (`~60 km` on sharp posteriors), causing Monte Carlo histogram noise to report `frac_multimodal ≈ 0.95` on unimodal posteriors. Fixed in `src/mh370_fusion/engines.py` (`range=(0.0, s_max)`), verified by permanent regression test `tests/test_assumptions_and_repro.py::test_smc_unimodal_mode_count_regression`, and the full 4,000-trial benchmark was regenerated from `HEAD` so `results/benchmark_summary.json` reproduces bit-for-bit on a fresh clone.
- **`compute_roc_auc` tie handling (R2):** The initial implementation in `src/mh370_fusion/benchmark.py` assigned arbitrary `np.argsort` ranks instead of average ranks on tied inputs (returning `0.0` instead of `0.5` on identical score vectors, despite continuous Regime 4 float scores having no exact ties). Fixed to use `scipy.stats.rankdata(all_scores, method="average")` and locked with permanent regression test `tests/test_assumptions_and_repro.py::test_roc_auc_tied_scores_regression`.

## 6. Pre-Registration (`FREEZE.md`) Deviation & Notation Disclosures (R3)
- **Cross-arc planted-site support (`|d_perp*| <= 120 km` vs `<= 45 km` in `FREEZE.md:24`):**
  - *Deviation:* `FREEZE.md` (left unedited as an immutable pre-registration artifact) specified drawing planted sites within `|d_perp*| <= 45 km` ("except in unsearched-flank stress tests"). The benchmark implementation (`observables.py:generate_trials`, default `d_perp_prior_halfwidth_km = 120.0`) instead draws planted sites uniformly across the full `[-120, +120] km` inference corridor. Consequently, only **37.4%** of unconditional clean trials (`N = 1,000`) and **28.6%** of sonar-non-detected clean trials (`N = 1,000`) fall within `|d_perp*| <= 45 km`, placing most planted sites outside the `|d_perp| <= 40 km` searched sonar corridor.
  - *Rationale:* Matching the planted-site generating support to the `[-120, +120] km` inference prior is mathematically required for exact Bayes 90% HPD coverage calibration (`~0.900`) across the full corridor.
  - *Sensitivity Check (`N = 500` Clean Regime 1 trials, `GridExact`, seeds `10001` / `10501`):* Re-evaluating with planted sites restricted to `|d_perp*| <= 45 km` (while retaining the `[-120, +120] km` inference prior) leaves the `<20 km` identifiability boundary completely unchanged:

| Ablation Subset ($N = 500$, `GridExact`) | `|d_perp*| <= 45 km` RMSE Mean / MAP (km) | `|d_perp*| <= 120 km` RMSE Mean / MAP (km) | `|d_perp*| <= 45 km` $P(<20\text{ km})$ Mean | `|d_perp*| <= 120 km` $P(<20\text{ km})$ Mean | `|d_perp*| <= 45 km` HPD90 Cov | `|d_perp*| <= 120 km` HPD90 Cov |
|---|---:|---:|---:|---:|---:|---:|
| `BTO+BFO+Fuel` | 181.540 / 188.689 | 181.628 / 188.641 | 7.4% | 8.0% | 0.896 | 0.890 |
| `BTO+BFO+Fuel+Drift` | 164.110 / 168.846 | 164.118 / 168.816 | 8.8% | 8.8% | 0.894 | 0.900 |
| `BTO+BFO+Fuel+Drift+Sonar` | 160.130 / 169.609 | 168.947 / 173.146 | 12.0% | 7.4% | 0.908 | 0.902 |
| `Hydro_only` | 23.612 / 24.002 | 22.709 / 23.417 | 62.6% | 63.8% | 0.920 | 0.930 |
| **`BTO+Hydro`** | **18.169 / 18.216** | **18.125 / 18.363** | **72.6%** | **72.4%** | **0.918** | **0.918** |
| **`All_no_Sonar`** | **17.980 / 18.127** | **17.937 / 18.148** | **72.2%** | **73.0%** | **0.916** | **0.908** |
| **`All_6`** | **18.095 / 18.251** | **17.989 / 18.258** | **74.2%** | **75.6%** | **0.908** | **0.922** |

- **Minor `FREEZE.md` notation & protocol clarifications:**
  1. **BFO sign convention (`FREEZE.md:32` vs `observables.py:123`):** `FREEZE.md:32` wrote `-(f_0/c)(v_ac - v_sat)·u`, whereas `observables.py:123` implements the physically correct `+(f_0/c)(v_ac - v_sat)·u_los` for `u_los` pointing from aircraft to satellite (self-consistent across forward simulator and all three inference engines).
  2. **7th-arc length (`FREEZE.md:13`):** `FREEZE.md:13` gave a rough estimate of `~2,100 km`, whereas the exact WGS84 25°S–40°S 7th-arc length computed by `ArcCorridor.build()` is `2,429.955 km`.
  3. **Unpaired clean subsets in Regime 1 (`benchmark.py:141-146`):** Non-Sonar ablations in Regime 1 are evaluated on `trials_clean_uncond` (seed `10001`, $N = 1,000$), while Sonar-active ablations are evaluated on `trials_clean_nondet` (seed `10501`, $N = 1,000$, conditioned on sonar non-detection) to preserve exact Bayes calibration (5,000 total trial objects generated across the 4-regime suite).

## 7. Clean-Room Scope
- This lane strictly evaluates synthetic planted crash sites and scrambled nulls using public WGS84 geodesy and standard physics models. No real MH370 data were scored; results remain strictly private.
