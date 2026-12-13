# ASSUMPTIONS.md — Mathematical Proofs & Concrete Counterexamples

Every implicit assumption in the multi-observable Bayesian fusion pipeline is audited below with either a mathematical proof or an executable numerical counterexample (reproducible via `PYTHONPATH=src .venv/bin/python -m mh370_fusion.assumptions_experiments`).

---

## Assumption 1: Conditional Independence of Observables ($\rho = 0$)

**Implicit assumption:** Given crash location $\mathbf{x}$, the measurement/nuisance residuals of BFO and Fuel are conditionally independent ($\rho = 0$), so $\log L(\mathbf{x}) = \log L_{\text{BTO}} + \log L_{\text{BFO}} + \log L_{\text{Fuel}} + \dots$

**Status: FALSE (Counterexample + Exact Fisher Information Theorem).**

**Mathematical Proof:**  
Let two observables have local along-arc sensitivities $g_1 = \partial \mu_1 / \partial s$, $g_2 = \partial \mu_2 / \partial s$, marginal scales $\sigma_1, \sigma_2$, and residual correlation $\rho \in (-1, 1)$ (induced physically by shared wind/groundspeed error). The exact bivariate Fisher information for $s$ is:
$$I_{\text{corr}}(s) = \frac{1}{1-\rho^2}\left(\frac{g_1^2}{\sigma_1^2} - 2\rho\frac{g_1 g_2}{\sigma_1 \sigma_2} + \frac{g_2^2}{\sigma_2^2}\right)$$
whereas the naive independent likelihood yields $I_{\text{indep}}(s) = g_1^2/\sigma_1^2 + g_2^2/\sigma_2^2$.
- When $\rho \cdot (g_1 g_2) < 0$ (opposite-sign gradients with positive noise correlation), $I_{\text{corr}}(s) > I_{\text{indep}}(s)$: common-mode wind error partially cancels, so naive independence *overestimates* posterior area and *underuses* the data.
- When $\rho \cdot (g_1 g_2) > 0$ (same-sign gradients with positive noise correlation), $I_{\text{corr}}(s)$ can drop strictly below $I_{\text{indep}}(s)$, causing naive independence to *double-count* correlated information and collapse 90% CI coverage.

**Concrete Numerical Counterexample (`results/assumptions_experiments.json`, $N = 500$, `BTO+BFO+Fuel`, $\rho_{\text{true}} = 0.80$):**
- Along the 7th arc from 40°S ($s=0$) to 25°S ($s=2430\text{ km}$), $\mu_{\text{BFO}}$ increases from $-756.06\text{ Hz}$ to $-701.11\text{ Hz}$ ($g_1 > 0$) while $\mu_{\text{Fuel}}$ decreases from $5324.8\text{ km}$ to $3536.2\text{ km}$ ($g_2 < 0$).
- Naive independence ($\rho_{\text{model}} = 0.0$): 90% HPD coverage = **$0.9300$**, mean 90% HPD area = **$21,993.3\text{ km}^2$**.
- Exact bivariate likelihood ($\rho_{\text{model}} = 0.80$): 90% HPD coverage = **$0.9000$** (exact!), mean 90% HPD area = **$12,901.9\text{ km}^2$** (41.3% sharper without losing calibration).

---

## Assumption 2: Heavy-Tailed Likelihoods Guarantee Outlier Resistance for Both MAP and Posterior Mean

**Implicit assumption:** Replacing Gaussian likelihoods with Huber or Student-t ($\nu = 3$) automatically protects both the MAP estimate and posterior mean against any single corrupted observable.

**Status: PARTIALLY FALSE — Two Concrete Counterexamples ("Bounded vs Redescending Influence" and "Spike-vs-Mass Precision Dominance").**

**Mathematical Proof:**
1. **Huber vs Student-t influence function:** For standardized residual $z = (y - \mu(x))/\sigma$, Huber loss has score $\psi_{\text{Huber}}(z) = \text{clip}(z, -k, k)$, whose gradient wrt $x$ stays constant at $\pm k / \sigma$ as $|z| \to \infty$. If one sensor has $10\times$ smaller $\sigma$ than the other sensors (e.g., Hydro $\sigma \approx 15\text{ km}$ vs Fuel/Drift $\sigma \approx 200\text{ km}$), Huber's bounded gradient $k/\sigma_{\text{Hydro}}$ *still overwhelms* the consensus of all low-precision sensors! By contrast, Student-t has a **redescending** score $\psi_{t_\nu}(z) = \frac{(\nu+1)z}{\nu + z^2} \to 0$ as $|z| \to \infty$, so a $12\sigma$ outlier exerts vanishing gradient near the true site.
2. **Spike-vs-Mass Precision Dominance (Student-t MAP failure):** Even under Student-t, a corrupted high-precision sensor creates a narrow local mode of width $\sim \sigma_{\text{Hydro}}$ and height $\propto \sigma_{\text{Hydro}}^{-2} (1 + z_{\text{others}}^2/\nu)^{-(\nu+d)/2}$. Meanwhile, the consensus of broad sensors creates a wide mode of width $\sim \sigma_{\text{broad}}$ and much lower peak density, even though its *integrated probability mass* ($\text{height} \times \text{area}$) dominates! Thus **MAP (`argmax`) can jump to the high-density, low-mass corrupted spike**, whereas the **posterior mean and 90% HPD region remain anchored on the true consensus hill**.

**Concrete Numerical Counterexamples (`results/assumptions_experiments.json`, $12\sigma$ single-sensor corruption on `All_no_Sonar`):**

| Corrupted Sensor | Gaussian (Mean / MAP km) | Huber $k=1.5$ (Mean / MAP km) | Student-t $\nu=3$ (Mean / MAP km) |
|---|---:|---:|---:|
| **BTO ($12\sigma$ glitch)** | 72.04 / 73.37 | 34.33 / 17.99 | **30.97 / 0.94** |
| **Hydro ($12\sigma$ wrong event)** | 136.96 / 134.90 | 190.19 / 206.76 | **50.26** / 217.23 |

- Under $12\sigma$ BTO corruption, Student-t MAP recovers **$0.94\text{ km}$** (vs $17.99\text{ km}$ Huber and $73.37\text{ km}$ Gaussian).
- Under $12\sigma$ Hydro corruption, Huber is actually *worse* than Gaussian ($190.2 / 206.8\text{ km}$), while Student-t cuts posterior mean error to **$50.26\text{ km}$** (and retains `in_hpd90 = True`) even as pointwise MAP is captured by the Hydro needle spike ($217.23\text{ km}$). **Operational rule:** Under heavy-tailed fusion with heterogeneous sensor precisions, use **posterior mass / posterior mean / HPD regions**, never bare pointwise MAP alone!

---

## Assumption 3: Spatial Prior Insensitivity Along the 7th Arc

**Implicit assumption:** The choice of along-arc prior $\pi(\mathbf{x})$ (uniform vs northern/southern flight-model prior) has minor impact on posterior localization.

**Status: REGIME-DEPENDENT (Proved via Concrete Counterexample).**

**Concrete Numerical Test (`results/assumptions_experiments.json`):**  
Compare a southern-centered prior $\mathcal{N}(-37^\circ, 2.5^\circ)$ vs a northern-centered prior $\mathcal{N}(-28^\circ, 2.5^\circ)$ on the exact same clean observation at $s = 1400\text{ km}$:
- **Without Hydro (`BTO+BFO+Fuel+Drift`, degenerate/weak along-arc likelihood):** Switching prior shifts the posterior mean by **$245.43\text{ km}$** (`uniform err = 0.44 km`, `south prior err = 122.82 km`, `north prior err = 122.62 km`). The prior dominates the along-arc estimate!
- **With Hydro (`All_6`, sharp $<20\text{ km}$ likelihood):** The exact same prior shift moves the posterior mean by only **$2.99\text{ km}$** (`uniform err = 2.89 km`, `south prior err = 1.37 km`, `north prior err = 4.36 km`) — an **82× reduction** in prior sensitivity.

---

## Assumption 4: Unbiased Sonar-Completeness Negative Evidence ($1 - \eta P_{\text{det}}(\mathbf{x})$)

**Implicit assumption:** Weighting the posterior by $L_{\text{sonar}}(\mathbf{x}) = 1 - \eta P_{\text{det}}(\mathbf{x})$ with high assumed detection efficiency ($\eta = 0.95\text{–}0.99$) strictly improves localization without introducing bias.

**Status: FALSE when $\eta_{\text{model}} > \eta_{\text{true}}$ (Counterexample).**

**Mathematical Mechanism:**  
If terrain shadows, acoustic grazing-angle gaps, or buried debris reduce true detection efficiency to $\eta_{\text{true}} = 0.65$ while the analyst assumes $\eta_{\text{model}} = 0.95\text{–}0.99$, then any true crash site surviving inside the searched corridor receives an artificial likelihood penalty of $\frac{1 - 0.99 \times 0.92}{1 - 0.65 \times 0.92} \approx 0.22$ (over $-1.5$ nats), actively *evicting* posterior mass out of the searched zone into artificial twin modes at the northern and southern corridor boundaries!

**Concrete Numerical Counterexample (`results/assumptions_experiments.json`, $N = 400$ searched-zone sites with $\eta_{\text{true}} = 0.65$, subset `BTO+BFO+Fuel+Drift+Sonar`):**

| Assumed $\eta_{\text{model}}$ | 90% HPD Coverage | RMSE Mean (km) | RMSE MAP (km) | Multi-Modal Fraction |
|---:|---:|---:|---:|---:|
| `0.00` (ignore sonar) | 0.9475 | 125.39 | 130.39 | 0.0000 |
| `0.50` | 0.9375 | 129.16 | 141.38 | 0.0000 |
| `0.65` (exact truth) | 0.9325 | 131.60 | 147.75 | 0.0000 |
| `0.80` (Engine C tempered) | 0.9300 | 135.55 | 159.50 | 0.0275 |
| `0.95` (Engine A nominal) | 0.9175 | 142.97 | 169.91 | 0.1700 |
| `0.99` (overconfident) | 0.9125 | 146.24 | 170.76 | 0.2600 |

Overconfident sonar weighting ($\eta = 0.99$) degrades MAP RMSE by **$+40.4\text{ km}$** on searched-zone survivors and artificially splits **26.0%** of unimodal posteriors into false multi-modal edge peaks!

---

## Assumption 5: WGS84 Curvilinear Area Jacobian & Grid Discretization

**Implicit assumption:** A uniform grid in $(s, d_\perp)$ has uniform WGS84 surface area and negligible MAP quantization error.

**Status: VERIFIED & CORRECTED IN CODE.**
- Because the 7th arc has nonzero geodesic curvature ($\kappa \approx 1/R_{\text{arc}}$), the surface area Jacobian $J(s, d_\perp) = \|\partial\mathbf{p}/\partial s \times \partial\mathbf{p}/\partial d_\perp\|$ spans $[0.98090, 1.01875]$ ($3.86\%$ total range, $\approx \pm 1.9\%$) across $d_\perp \in [-120, +120]\text{ km}$. `GridExactFusion` weights grid cells by exact WGS84 surface area (`cell_area_km2` with trapezoidal boundary weights), whereas `_draw_site_from_prior` and `TemperedSMCFusion` sample/accept uniformly in $(s, d_\perp)$ without $\log J$. The discrepancy is negligible ($\Delta \log Z \approx 0.013$ nats on `All_6`), and `GridExactFusion` agrees with grid-free `TemperedSMCFusion` well within $< 1.5$ nats (`tests/test_physics_and_engines.py::test_grid_vs_smc_agreement_log_evidence_and_mean`).
- Discrete grid MAP on a $7.0 \times 5.0\text{ km}$ grid would impose a $\sim 2.5\text{ km}$ quantization floor; `_subgrid_quadratic_peak` removes this via 2D parabolic refinement, achieving $0.94\text{ km}$ error on noise-free tests.
