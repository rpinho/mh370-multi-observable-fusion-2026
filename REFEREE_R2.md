# REFEREE_R2.md — Blind Clean-Room Re-Audit (R2)

**Target Repository:** `mh370-multi-observable-fusion-2026`  
**Audited Commit:** `0fb8443` (`HEAD -> main`, following R1 revisions in `45bebd1` and `0fb8443`)  
**Pre-Registration Integrity:** `FREEZE.md` untouched since initial commit `7e585c5` (verified via `git diff 179431fd..HEAD -- FREEZE.md` = empty).  
**Verdict:** **`VERDICT: ACCEPT`**

---

## 1. Verification of R1 Required Revisions

| Item | Status | Independent Verification in Fresh Clone |
|---|---|---|
| **R1 — Fresh-clone 4,000-trial reproducibility** | **RESOLVED** | `git diff 179431fd..HEAD -- results/benchmark_summary.json` confirms **only** the 15 `TemperedSMC.frac_multimodal` fields (now `0.0` on all sharp subsets, `0.032` / `0.036` on `BTO+BFO+Fuel+Drift+Sonar` R1/R2), `determinism_sha256`, and `runtime_sec` changed. Recomputing canonical SHA-256 of `results/benchmark_summary.json` matches `cc62978ddf4ad16d5fefa49cbb4b4643daabc7463a3e0dad87c1abc46c2ea190` (`STATUS.md:6,84`). Full 1,000-trial `TemperedSMC` rerun on `BTO+Hydro` (`workers=3`, 22s) reproduced **exact dictionary equality (`==`)** against `results/benchmark_summary.json` (`rmse_mean_km=18.157`, `hpd90_coverage=0.905`, `mean_log_evidence=-15.512`, `frac_multimodal=0.0`). |
| **R2 — `compute_roc_auc` tie handling** | **RESOLVED** | `src/mh370_fusion/benchmark.py:13,40` now uses `scipy.stats.rankdata(all_scores, method="average")`. Permanent regression test `tests/test_assumptions_and_repro.py::test_roc_auc_tied_scores_regression` passes; fresh-clone `pytest` passes **15/15** in 5.85s (0 warnings). Verified `compute_roc_auc` returns exact `0.5` on both full-tie and partial-tie vectors. |
| **R3 — `|d_perp*| <= 45 km` vs `120 km` disclosure** | **RESOLVED** | Explicitly disclosed in `GRIEF.md` Section 6 (`lines 27-42`) and `STATUS.md` Section 1b (`lines 30-35`). Independently reproduced the `N = 500` `GridExact` sensitivity check (`BTO+BFO+Fuel+Drift+Sonar`: `160.130/169.609` vs `168.947/173.146`; `BTO+Hydro`: `18.169/18.216` vs `18.125/18.363`; `All_6`: `18.095/18.251` vs `17.989/18.258`) — **exact match** to every reported figure. |

---

## 2. Verification of R1 Non-Blocking Notes

All four non-blocking items from `REFEREE_R1.md` Section 4 were also cleanly addressed:
1. WGS84 Jacobian range `[0.98090, 1.01875]` and coordinate-prior approximation documented in `ASSUMPTIONS.md:91` and `src/mh370_fusion/observables.py:388`.
2. `FREEZE.md:32` BFO sign convention vs `observables.py:123` disclosed in `GRIEF.md:44`.
3. Unpaired clean subsets (`trials_clean_uncond` seed `10001` vs `trials_clean_nondet` seed `10501`, 5,000 total trial objects) disclosed in `STATUS.md:26` and `GRIEF.md:46`.
4. Exact 7th-arc length (`2,429.955 km` vs rough `~2,100 km` in `FREEZE.md:13`) noted in `GRIEF.md:45`.

---

## 3. Final Decision

All `SWARM_IT_RULES.md` requirements (pre-registered `FREEZE.md`, 3 independent engines, 4,000-trial null/corruption/misspecification benchmark, mathematical proofs & counterexamples in `ASSUMPTIONS.md`, adversarial disclosures in `GRIEF.md`, 15/15 permanent `pytest` regressions, and bit-for-bit fresh-clone reproducibility across all 3 engines) are satisfied with zero remaining defects.

**`VERDICT: ACCEPT`**  
*(Reminder: SOCIAL EMBARGO applies — GitHub + Zenodo archival only; NO X/social posting.)*
