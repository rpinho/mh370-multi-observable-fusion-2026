# FREEZE.md — Pre-Registered Benchmark Protocol

**Lane:** `mh370_multi_observable_fusion`  
**Status:** FROZEN BEFORE BENCHMARK EXECUTION  
**Scope:** Strictly synthetic, clean-room methodological benchmark of multi-observable Bayesian fusion and spatial identifiability along the Southern Indian Ocean 7th-arc corridor (25°S–40°S), using public WGS84 geodesy and standard physics models only. No real/external MH370 target scoring is performed; no external lane outputs or handoffs are consulted.

---

## 1. Geodetic Coordinate System & Search Domain

- **Earth Model:** Public WGS84 ellipsoid ($a = 6378.137\text{ km}$, $f = 1/298.257223563$, $b = a(1-f)$, $e^2 = 2f - f^2$).
- **Satellite Reference (00:19 UTC):** Nominal geostationary satellite Inmarsat 3F1 at $\phi_{\text{sat}} = 1.65^\circ\text{N}$, $\lambda_{\text{sat}} = 64.50^\circ\text{E}$, altitude $h_{\text{sat}} = 35786.0\text{ km}$, velocity $\mathbf{v}_{\text{sat}} = (0, 0, 2.5)\text{ m/s}$ in ECEF (slight orbital inclination rate).
- **Nominal 7th-Arc Locus:** Constant slant-range contour $R(\phi, \lambda) = R_7$ anchored at $(\phi_0, \lambda_0) = (-34.5^\circ, 93.0^\circ\text{E})$, spanning latitude $\phi \in [-40.0^\circ, -25.0^\circ]$ (~2,100 km along-arc length).
- **Arc-Aligned Parameterization $(s, d_\perp)$:**
  - $s \in [0, L]$: along-arc geodesic coordinate mapped monotonically to reference latitude $\phi_{\text{arc}}(s) \in [-40^\circ, -25^\circ]$.
  - $d_\perp \in [-120\text{ km}, +120\text{ km}]$: cross-arc surface offset perpendicular to the constant-range contour (positive = away from satellite / increasing slant range).
  - Exact mapping $(s, d_\perp) \leftrightarrow (\phi, \lambda)$ via WGS84 local tangent frame + ECEF projection onto the ellipsoid ($h=0$).
- **Distance Metric:** Exact WGS84 Vincenty ellipsoidal geodesic distance (fallback to high-precision Andoyer-Lambert if antipodal; accuracy $< 0.01\text{ km}$).

---

## 2. Six Forward Physics Observable Models

Given planted crash site $\mathbf{x}^* = (\phi^*, \lambda^*)$ (drawn within 25°S–40°S and $|d_\perp^*| \le 45\text{ km}$ around the 7th arc, except in unsearched-flank stress tests):

1. **BTO (Burst Timing Offset):**
   - $y_{\text{BTO}} = \frac{2}{c}(R(\mathbf{x}^*) - R_7) + \delta t_{\text{bias}} + \epsilon_{\text{BTO}}$ ($\mu\text{s}$).
   - Measurement noise $\sigma_{\text{BTO}} = 29\,\mu\text{s}$; nuisance timing bias $\delta t_{\text{bias}} \sim \mathcal{N}(0, 25^2)\,\mu\text{s}$.
   - Combined marginal cross-range scale $\sigma_{\text{BTO,eff}} = \sqrt{29^2 + 25^2} \approx 38.3\,\mu\text{s}$ ($\approx 8.8\text{ km}$ surface cross-arc $1\sigma$ at 34.5°S).

2. **BFO (Burst Frequency Offset):**
   - $y_{\text{BFO}} = -\frac{f_0}{c}(\mathbf{v}_{\text{ac}}(\mathbf{x}^*) - \mathbf{v}_{\text{sat}}) \cdot \hat{\mathbf{u}}(\mathbf{x}^*) + \Delta f_{\text{osc}} + \epsilon_{\text{BFO}}$ ($\text{Hz}$), with $f_0 = 1.6465\text{ GHz}$.
   - Nominal cruise track southward along the arc corridor ($v_g = 240\text{ m/s}$, heading aligned with 18:25 UTC to $\mathbf{x}^*$ geodesic plus wind perturbation $w \sim \mathcal{N}(0, \sigma_w^2)$).
   - Nuisances: oscillator drift $\Delta f_{\text{osc}} \sim \mathcal{N}(0, 5.0^2)\text{ Hz}$, terminal descent vertical rate $v_z \sim \mathcal{N}(-5.0, 6.0^2)\text{ m/s}$, measurement noise $\sigma_{\text{BFO}} = 4.0\text{ Hz}$.
   - Produces a realistic broad along-arc constraint ($\sim 250\text{–}400\text{ km}$ $1\sigma$) and shares a correlated wind nuisance ($\rho = 0.5$) with Fuel.

3. **Fuel / Range Endurance Envelope:**
   - $y_{\text{Fuel}} = D_{\text{WGS84}}(\mathbf{x}_{18:25}, \mathbf{x}^*) + \delta D_{\text{wind}} + \epsilon_{\text{Fuel}}$ ($\text{km}$), from nominal 18:25 UTC turn $(6.5^\circ\text{N}, 96.3^\circ\text{E})$.
   - Nuisance wind/burn uncertainty $\sigma_{\text{Fuel}} = 180\text{ km}$, correlated with the BFO wind nuisance ($\rho = 0.5$ in data generation).

4. **Hydroacoustic (CTBTO HA01 Cape Leeuwin & HA08 Diego Garcia):**
   - Stations: HA01 $(-34.89^\circ, 114.15^\circ\text{E})$, HA08 $(-7.30^\circ, 72.40^\circ\text{E})$.
   - Effective SOFAR sound speed $c_{\text{eff}} = 1.480\text{ km/s}$.
   - Observables:
     - HA01 arrival bearing $\alpha_1 = \text{az}_{\text{HA01}}(\mathbf{x}^*) + \epsilon_{\alpha_1}$, $\sigma_{\alpha_1} = 0.6^\circ$ ($\approx 19\text{ km}$ cross-bearing at 1,800 km).
     - Differential travel time $\Delta t_{12} = \frac{d_1(\mathbf{x}^*) - d_2(\mathbf{x}^*)}{c_{\text{eff}}} + \epsilon_{\Delta t}$, $\sigma_{\Delta t} = 8.0\text{ s}$ ($\approx 12\text{ km}$ along hyperbola, canceling unknown impact time $t_0$).
   - High precision when uncorrupted; prime target for single-observable corruption (bearing bias / wrong-event time offset).

5. **Oceanographic Drift (Western Indian Ocean Debris Arrivals):**
   - $N_{\text{debris}} = 8$ synthetic debris items whose mean arrival time $\bar{T}_{\text{arr}}(\phi)$ and mean landing latitude $\bar{\phi}_{\text{land}}(\phi)$ vary smoothly with release latitude $\phi \in [-40^\circ, -25^\circ]$ (capturing South Equatorial / Indian Ocean Gyre transport), observed as sufficient statistics $(\bar{T}_{\text{obs}}, \bar{\phi}_{\text{obs}})$ with eddy-diffusive + windage nuisance uncertainty ($\sigma_{\bar{T}} = 55\text{ days}$, $\sigma_{\bar{\phi}} = 2.2^\circ$).
   - Equivalent along-arc resolution $\sim 280\text{–}380\text{ km}$ $1\sigma$; uninformative cross-arc.

6. **Sonar Completeness (Negative Search Evidence):**
   - Deterministic public-style spatial search-completeness field $P_{\text{det}}(\mathbf{x}) \in [0, 0.92]$ modeling a searched corridor from $39.0^\circ\text{S}$ to $32.5^\circ\text{S}$ within $|d_\perp| \le 40\text{ km}$, containing realistic rugged-terrain holidays (3 localized depressions where $P_{\text{det}}$ drops to $0.25\text{–}0.35$).
   - Likelihood of non-detection: $L_{\text{sonar}}(\mathbf{x}) = 1 - \eta P_{\text{det}}(\mathbf{x})$ with nominal efficiency $\eta = 0.95$.
   - In Regime 1 (Clean), planted sites are drawn conditional on non-detection ($p(\mathbf{x}^* \mid \text{no det}) \propto \pi(\mathbf{x}^*)(1 - \eta P_{\text{det}}(\mathbf{x}^*))$). In Regime 2 (Misspecified), true $\eta_{\text{true}} = 0.65$ while naive engines assume $\eta = 0.95$, explicitly probing sonar-completeness weighting bias.

---

## 3. Three Independent Fusion & Inference Engines

1. **Engine A — Exact Grid-Based Bayesian Log-Likelihood Fusion (`GridExactFusion`):**
   - Evaluates exact joint log-posterior on a fine 2D arc-aligned WGS84 grid ($N_s = 301$, $N_\perp = 49$; resolution $\approx 7.0\text{ km} \times 5.0\text{ km}$ with sub-grid quadratic MAP refinement).
   - Analytical marginalization over Gaussian nuisance parameters (including the joint 2D covariance between BFO and Fuel).
   - Outputs posterior mean, MAP, exact 90% HPD credible region area and membership indicator, marginal log-evidence $\log Z$, and conflict/chi-squared diagnostic.

2. **Engine B — Tempered Sequential Monte Carlo Multi-Modal Sampler (`TemperedSMCFusion`):**
   - Grid-free continuous-space particle inference ($N_p = 600$ particles in $(s, d_\perp)$).
   - Adaptive inverse-temperature ladder $0 = \beta_0 < \beta_1 < \dots < \beta_T = 1$ selected by bisection so $\text{ESS}(\beta_t) = 0.65 N_p$.
   - Systematic resampling + covariance-adapted random-walk Metropolis-Hastings rejuvenation (3 steps per temperature stage) with boundary reflection.
   - Outputs particle-weighted posterior mean, MAP particle, KDE/weighted-HPD 90% credible region coverage & area, and mode count (via 1D along-arc mixture/dip check).

3. **Engine C — Robust Student-t / Huber Heavy-Tailed Fusion (`RobustStudentTFusion`):**
   - Replaces Gaussian log-likelihoods for each observable group with heavy-tailed Student-t log-likelihoods ($\nu = 3.0$ degrees of freedom; plus Huber-bounded residual cap in unit tests for comparison), and conservative sonar efficiency tempering ($\eta_{\text{robust}} = 0.80$).
   - Evaluated on the same WGS84 coordinate system with marginalization over nuisance scales, preserving calibration under clean data while preventing a single corrupted observable from pulling the posterior off-target.

---

## 4. Ablation Matrix (10 Observable Combinations)

| ID | Subset Name | Active Observables |
|---|---|---|
| A1 | `BTO_only` | BTO |
| A2 | `BTO+BFO` | BTO, BFO |
| A3 | `BTO+BFO+Fuel` | BTO, BFO, Fuel |
| A4 | `BTO+BFO+Fuel+Drift` | BTO, BFO, Fuel, Drift |
| A5 | `BTO+BFO+Fuel+Drift+Sonar` | BTO, BFO, Fuel, Drift, Sonar |
| A6 | `Hydro_only` | Hydro |
| A7 | `BTO+Hydro` | BTO, Hydro |
| A8 | `BTO+BFO+Fuel+Hydro` | BTO, BFO, Fuel, Hydro |
| A9 | `All_no_Sonar` | BTO, BFO, Fuel, Hydro, Drift |
| A10 | `All_6` | BTO, BFO, Fuel, Hydro, Drift, Sonar |

---

## 5. Benchmark Regimes & Sample Sizes (4,000 Total Trials)

All trials use deterministic NumPy `Generator(PCG64(seed))` streams.

1. **Regime 1 — Clean Nominal ($N = 1,000$ planted crash sites):**
   - True sites distributed across 25°S–40°S (conditional on non-detection when Sonar is active), realistic correlated BFO–Fuel errors ($\rho = 0.5$), no outliers.
   - Evaluated across all 10 ablation subsets (Engine A across all 10; Engines A, B, C head-to-head on key subsets `BTO+BFO+Fuel+Drift+Sonar`, `BTO+Hydro`, `All_no_Sonar`, `All_6` — and full 3-engine comparison on `All_6`, `All_no_Sonar`, `BTO+BFO+Fuel+Drift+Sonar`, `BTO+Hydro`).

2. **Regime 2 — Correlated Model Misspecification ($N = 1,000$ planted crash sites):**
   - Unmodeled systematic perturbations: BFO–Fuel correlation increased to $\rho = 0.75$ + heavy-tailed wind ($t_4$), SOFAR sound-speed bias $\pm 0.015\text{ km/s}$, Drift windage bias $\pm 45\text{ days}$, and overconfident Sonar ($\eta_{\text{true}} = 0.65$ vs assumed $\eta = 0.95$).

3. **Regime 3 — Single-Observable Corruption ($N = 1,000$ planted crash sites):**
   - Exactly 1 randomly selected observable among `{BTO, BFO, Fuel, Hydro, Drift}` receives a severe outlier injection ($6\sigma$–$14\sigma$ bias, e.g., Hydro bearing offset $\pm 6^\circ$–$12^\circ$ or $\Delta t$ offset $\pm 80$–$160\text{ s}$; BTO clock glitch $\pm 250$–$500\,\mu\text{s}$; Drift bias $\pm 350$–$600\text{ days}$; Fuel bias $\pm 1200$–$2000\text{ km}$; BFO oscillator jump $\pm 60$–$120\text{ Hz}$).
   - Evaluates outlier-corruption resilience across Engines A, B, and C!

4. **Regime 4 — Scrambled-Observable Null Controls ($N = 1,000$ null trials):**
   - Each observable in a trial is generated from an *independent* random crash site along 25°S–40°S (zero shared true location).
   - Evaluates: (a) false `<20 km` localization rate relative to the BTO-generating site, and (b) conflict-detection power / ROC-AUC of the minimum normalized negative log-likelihood ($\chi^2_{\min}/\text{dof}$) and Bayes factor $\log Z$ separating coherent sites from scrambled nulls.

---

## 6. Primary Evaluation Metrics

For every `(regime, subset, engine)` cell:
- **Localization RMSE (km):** $\sqrt{\frac{1}{N}\sum_{i=1}^N d_{\text{WGS84}}(\hat{\mathbf{x}}_i, \mathbf{x}_i^*)^2}$ for both Posterior Mean and MAP.
- **Median Error (km):** $\text{median}_i\, d_{\text{WGS84}}(\hat{\mathbf{x}}_i, \mathbf{x}_i^*)$.
- **Sub-20 km Localization Rate:** $P(d_{\text{WGS84}}(\hat{\mathbf{x}}_i^{\text{MAP}}, \mathbf{x}_i^*) < 20\text{ km})$.
- **90% Credible Region (HPD) Coverage:** Empirical fraction of true sites $\mathbf{x}_i^*$ inside the 90% HPD set (nominal target: $0.900 \pm 0.019$ for $N=1000$).
- **Mean 90% HPD Area ($\text{km}^2$):** Sharpness / identifiability measure.
- **Null Rejection ROC-AUC & TPR at 5% FPR:** Separation of Regime 4 scrambled nulls from Regime 1 coherent sites.

---

## 7. Reproducibility & Verification Contract

- `FREEZE.md` is committed to git before any benchmark code is executed on the 4,000-trial suite.
- Every bug discovered during implementation or testing becomes a permanent `pytest` regression test in `tests/`.
- `ASSUMPTIONS.md` proves or gives explicit numerical counterexamples for: (1) independence of observables, (2) heavy-tail outlier dominance, (3) prior sensitivity, and (4) sonar-completeness weighting bias.
- `GRIEF.md` adversarially critiques the benchmark and discloses any limitations.
- Fresh-clone rerun in a clean temporary directory must reproduce identical checksums/metrics to machine precision.
