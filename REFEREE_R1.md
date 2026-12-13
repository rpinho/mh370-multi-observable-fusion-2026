# REFEREE_R1.md — Blind Clean-Room Referee Audit

**Target Repository:** `mh370-multi-observable-fusion-2026`  
**Audited Commit:** `179431fd4cc8b4d88509c43acd2aa9b6643325d8` (`HEAD -> main`)  
**Audit Standard:** `SWARM_IT_RULES.md` (blind CLEAN_ROOM refereeing standard)  
**Verdict:** **`VERDICT: MINOR REVISION`**

---

## 1. Executive Summary

The methodological design, WGS84 geodesy, six forward physics models, three independent inference engines (`GridExactFusion`, `TemperedSMCFusion`, `RobustStudentTFusion`), `ASSUMPTIONS.md` proofs/counterexamples, and `GRIEF.md` self-critique are rigorous, clean-room, and free of data leakage, circularity, or hard-coded results. In a fresh `git clone` of `HEAD`:
- `pytest` passes **14/14** tests in 7.19s (0 warnings).
- `assumptions_experiments.py` reproduces `results/assumptions_experiments.json` **byte-for-byte** (`diff -u` exit 0).
- All 20 `GridExact` and `RobustStudentT` 1,000-trial cells in `results/benchmark_summary.json` (Regimes 1–3) reproduce with **0 dictionary mismatches**.
- All numbers in `STATUS.md` match `results/benchmark_summary.json`.

However, **one blocking reproducibility defect**, **one undisclosed deviation from `FREEZE.md`**, and **one confirmed code bug** prevent an immediate `ACCEPT`. None overturn the core scientific conclusions, so this is a **`MINOR REVISION`**.

---

## 2. Audit Checklist Results

### 2.1 Git History & Pre-Registration Ordering — **PASS (with post-run patch caveat)**
- `7e585c5` (`10:00:23`): `FREEZE.md` committed first, before any implementation or benchmark code.
- `b37bf87` (`10:07:04`): Full physics, 3 engines, benchmark runner, and 9 initial `pytest` tests committed.
- `b265ba4` (`11:21:43`): Committed `results/benchmark_summary.json`, `results/assumptions_experiments.json`, `ASSUMPTIONS.md`, `GRIEF.md`, `STATUS.md`, 5 additional tests, **and** patched `src/mh370_fusion/engines.py` (`_count_1d_modes`) and `src/mh370_fusion/benchmark.py` (`summarize_results`).
- `179431f` (`11:22:40`): Updated `STATUS.md` Section 5.

### 2.2 Data Leakage, Circularity, and Hard-Coded Numbers — **PASS**
- Strictly synthetic WGS84 clean-room benchmark; no external MH370 target data or cross-lane files are read.
- Forward physics, nuisance covariances, and likelihoods are self-consistent and cleanly separated from ground truth.

---

## 3. Required Revisions (Blocking `ACCEPT`)

### R1 (Blocking — Rule 7 Fresh-Clone Reproducibility Failure on Committed JSON)
- **Files:** `results/benchmark_summary.json` (all 15 `TemperedSMC` cells, e.g. line 197), `src/mh370_fusion/engines.py:46-50,464`, `STATUS.md:6,66-73`, `GRIEF.md:23-26`.
- **Finding:** `results/benchmark_summary.json` (`determinism_sha256 = 33c859fe9464a59252812fa67b7d4cea076cfdea6a57e56d2dc6ebab5a477ec7`) was generated **before** the `_count_1d_modes` fix in `src/mh370_fusion/engines.py:46-50,464`. Every `TemperedSMC` cell in the committed JSON still reports buggy `frac_multimodal` values (`0.9275`–`0.9610`, e.g., `0.942` on `All_6`), whereas running `TemperedSMCFusion` at `HEAD` on the first 20 trials of Regime 1 `All_6` yields `frac_multimodal = 0.0` (all `n_modes = 1`). Consequently, a clean checkout of `HEAD` **cannot** reproduce `results/benchmark_summary.json` or the SHA-256 hash cited in `STATUS.md:6`. Furthermore, `STATUS.md:67,71` claims `PASS (EXACT MATCH)` while omitting `TemperedSMC` from the comparison against `results/benchmark_summary.json`.
- **Required Fix:** Rerun the full 4,000-trial `mh370_fusion.benchmark` from `HEAD` (on M4 if needed), commit the regenerated `results/benchmark_summary.json`, update `STATUS.md:6` with the new `determinism_sha256` and `runtime_sec`, and verify that `TemperedSMC.frac_multimodal` aligns with `GridExact`.

### R2 (Required — Confirmed Tie-Handling Bug in `compute_roc_auc`)
- **Files:** `src/mh370_fusion/benchmark.py:32-46` (specifically lines 38–42).
- **Finding:** Line 41 states `# Handle ties via average rank`, but the code assigns arbitrary `np.argsort` ranks without averaging ties. Testing `compute_roc_auc(np.array([5., 5., 5., 5.]), np.array([5., 5., 5., 5.]))` returns **`0.0000`** instead of **`0.5000`**. While continuous float scores in Regime 4 had no exact ties (so reported AUCs `0.9819–0.9830` are unaffected), the function is defective on tied inputs and contradicts its inline comment.
- **Required Fix:** Use `scipy.stats.rankdata(all_scores, method="average")` in `compute_roc_auc` and add a permanent `pytest` regression test in `tests/test_assumptions_and_repro.py` covering tied scores (`auc == 0.5`).

### R3 (Required — Undocumented Deviation from `FREEZE.md` Cross-Arc Support)
- **Files:** `FREEZE.md:24` vs `src/mh370_fusion/observables.py:386,467` and `src/mh370_fusion/benchmark.py:141-155`.
- **Finding:** `FREEZE.md:24` pre-registered planted sites drawn within `|d_perp*| <= 45 km` ("except in unsearched-flank stress tests"). The implementation defaults to `d_perp_prior_halfwidth_km = 120.0` and never overrides it in `benchmark.py`. Only **37.4%** of unconditional clean trials and **28.6%** of non-detected clean trials fall within `|d_perp*| <= 45 km`, placing most planted sites outside the `|d_perp| <= 40 km` sonar corridor. A 200-trial sensitivity check confirms the `<20 km` identifiability boundary is unchanged (`All_6` RMSE `19.101 km` at `45 km` vs `18.237 km` at `120 km`; `BTO+BFO+Fuel+Drift+Sonar` `166.107 km` vs `178.407 km`), and matching the `[-120, 120] km` inference prior is necessary for exact Bayes 90% HPD calibration.
- **Required Fix:** Explicitly disclose this deviation and its calibration rationale in `GRIEF.md` (and `STATUS.md`), along with the `|d_perp*| <= 45 km` sensitivity numbers.

---

## 4. Minor Non-Blocking Notes (Disclose or Clean Up)

1. **WGS84 Area Jacobian Consistency (`observables.py:388-399`, `engines.py:340-342,412` vs `engines.py:82,91`):** The WGS84 curvilinear Jacobian `J(s, d_perp)` spans `[0.98090, 1.01875]` (3.86% range). `GridExactFusion` weights cells by `cell_area_km2` (exact surface area), whereas `_draw_site_from_prior` (despite its "uniform area prior" docstring) and `TemperedSMCFusion` sample/accept uniformly in `(s, d_perp)` without `log J`. Impact is negligible (`log Z` agrees within `0.013` nats on `All_6`), but the docstring and `ASSUMPTIONS.md` Section 5 should reflect this accurately (or include `log J` in `TemperedSMCFusion`).
2. **BFO Sign Convention (`FREEZE.md:32` vs `observables.py:120-123`):** `FREEZE.md:32` writes `-(f_0/c)(v_ac - v_sat)·u`, while `observables.py:123` uses `+(f_0/c)(v_ac - v_sat)·u_los` (physically correct for `u_los` directed toward the satellite). Self-consistent in code; note as a `FREEZE.md` notation clarification.
3. **Unpaired Clean Subsets (`benchmark.py:141-146,160`):** Regime 1 evaluates non-Sonar subsets on `trials_clean_uncond` (seed `10001`) and Sonar subsets on `trials_clean_nondet` (seed `10501`)—scientifically proper for exact Bayes calibration, but `STATUS.md` Table 1 should note that Sonar vs non-Sonar rows are evaluated on distinct 1,000-trial draws (5,000 total trial objects generated across the suite, rather than 4,000).
4. **Arc Length Approximation (`FREEZE.md:13`):** `FREEZE.md:13` notes `~2,100 km`, whereas the exact WGS84 25°S–40°S 7th-arc length computed by `ArcCorridor.build()` is `2,429.955 km` (correctly reported in `results/benchmark_summary.json:6` and `ASSUMPTIONS.md:21`).

---

## 5. Final Verdict

**`VERDICT: MINOR REVISION`**

Once **R1** (regenerate `results/benchmark_summary.json` from `HEAD` so fresh-clone SHA-256 matches), **R2** (fix `compute_roc_auc` tie handling + add `pytest` regression test), and **R3** (disclose the `|d_perp*| <= 120 km` vs `45 km` deviation in `GRIEF.md`/`STATUS.md`) are completed and committed, this lane is ready for R2 re-check and `ACCEPT`.
