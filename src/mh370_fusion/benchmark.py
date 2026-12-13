"""Full 4,000-trial multi-observable Bayesian fusion & identifiability benchmark runner."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import time
from typing import Any
import numpy as np
from scipy.stats import rankdata

from .engines import (
    FusionResult,
    GridExactFusion,
    RobustStudentTFusion,
    TemperedSMCFusion,
    build_grid_cache,
)
from .geodesy import ArcCorridor
from .observables import ABLATION_SUBSETS, PlantedTrial, generate_trials

REGIME_SEEDS = {
    "clean": 10001,
    "misspecified": 20002,
    "corrupted": 30003,
    "scrambled_null": 40004,
}


def compute_roc_auc(pos_scores: np.ndarray, neg_scores: np.ndarray) -> tuple[float, float]:
    """Compute exact ROC-AUC and TPR at 5% FPR (higher score = positive/null conflict)."""
    # Rank-based exact Mann-Whitney U AUC
    n_pos = len(pos_scores)
    n_neg = len(neg_scores)
    all_scores = np.concatenate([pos_scores, neg_scores])
    # Handle ties via average rank (exact Mann-Whitney U)
    ranks = rankdata(all_scores, method="average")
    pos_rank_sum = float(np.sum(ranks[:n_pos]))
    auc = (pos_rank_sum - 0.5 * n_pos * (n_pos + 1)) / (n_pos * n_neg)
    thresh_5pct = float(np.quantile(neg_scores, 0.95))
    tpr_at_5fpr = float(np.mean(pos_scores > thresh_5pct))
    return float(auc), float(tpr_at_5fpr)


def summarize_results(results: list[FusionResult]) -> dict[str, Any]:
    """Aggregate localization, coverage, sharpness, and conflict metrics."""
    if not results:
        return {"n_trials": 0}
    err_mean = np.array([r.err_mean_km for r in results], dtype=np.float64)
    err_map = np.array([r.err_map_km for r in results], dtype=np.float64)
    in_hpd = np.array([r.in_hpd90 for r in results], dtype=np.float64)
    area = np.array([r.hpd90_area_km2 for r in results], dtype=np.float64)
    log_z = np.array([r.log_evidence for r in results], dtype=np.float64)
    chi2 = np.array([r.chi2_min for r in results], dtype=np.float64)
    modes = np.array([r.n_modes for r in results], dtype=np.float64)

    return {
        "n_trials": len(results),
        "rmse_mean_km": round(float(np.sqrt(np.mean(err_mean**2))), 3),
        "rmse_map_km": round(float(np.sqrt(np.mean(err_map**2))), 3),
        "median_err_mean_km": round(float(np.median(err_mean)), 3),
        "median_err_map_km": round(float(np.median(err_map)), 3),
        "p_lt_20km_mean": round(float(np.mean(err_mean < 20.0)), 4),
        "p_lt_20km_map": round(float(np.mean(err_map < 20.0)), 4),
        "hpd90_coverage": round(float(np.mean(in_hpd)), 4),
        "hpd90_area_mean_km2": round(float(np.mean(area)), 1),
        "hpd90_area_median_km2": round(float(np.median(area)), 1),
        "mean_log_evidence": round(float(np.mean(log_z)), 3),
        "median_chi2_min": round(float(np.median(chi2)), 3),
        "frac_multimodal": round(float(np.mean(modes >= 2.0)), 4),
    }


def _smc_worker_chunk(args: tuple) -> list[FusionResult]:
    """Worker function for parallel TemperedSMC execution (deterministic per trial_id)."""
    trials_chunk, active_obs, smc_particles, smc_seed = args
    corridor = ArcCorridor.build()
    eng = TemperedSMCFusion(corridor=corridor, n_particles=smc_particles, seed=smc_seed)
    out: list[FusionResult] = []
    for tr in trials_chunk:
        out.append(
            eng.infer(
                obs=tr.obs,
                active_observables=active_obs,
                true_lat=tr.true_lat,
                true_lon=tr.true_lon,
                true_s_km=tr.true_s_km,
                true_dperp_km=tr.true_dperp_km,
                trial_seed_offset=tr.trial_id * 17 + len(active_obs) * 100003,
            )
        )
    return out


def run_smc_parallel(
    trials: list[PlantedTrial],
    active_obs: tuple[str, ...],
    smc_particles: int,
    workers: int,
    smc_seed: int = 20261213,
) -> list[FusionResult]:
    """Run TemperedSMC across trials with deterministic per-trial seeds and <=3 workers."""
    w = max(1, min(workers, 3))
    if w == 1 or len(trials) < 30:
        return _smc_worker_chunk((trials, active_obs, smc_particles, smc_seed))

    chunks = [trials[i::w] for i in range(w)]
    with ProcessPoolExecutor(max_workers=w) as pool:
        chunk_results = list(
            pool.map(_smc_worker_chunk, [(c, active_obs, smc_particles, smc_seed) for c in chunks])
        )
    # Reassemble in exact original trial_id order
    ordered: list[FusionResult | None] = [None] * len(trials)
    for offset, res_list in enumerate(chunk_results):
        for k, res in enumerate(res_list):
            ordered[offset + k * w] = res
    return [r for r in ordered if r is not None]


def run_benchmark(
    n_per_regime: int = 1000,
    smc_particles: int = 600,
    workers: int = 3,
    output_path: Path | None = None,
) -> dict[str, Any]:
    """Execute the full pre-registered FREEZE.md benchmark."""
    t0 = time.perf_counter()
    corridor = ArcCorridor.build()
    cache = build_grid_cache(corridor)
    eng_a = GridExactFusion(corridor, cache)
    eng_c = RobustStudentTFusion(corridor, cache)

    # Generate all 4 regimes (4 * n_per_regime total trials)
    # Note: for clean unconditional vs conditional calibration, we condition on sonar non-detection
    # (consistent with an unfound wreck) in Sonar-active benchmarks; for non-Sonar ablations in Regime 1,
    # we also generate unconditional trials so exact Bayes calibration is verified on every subset.
    trials_clean_uncond = generate_trials(
        "clean", n_per_regime, REGIME_SEEDS["clean"], corridor, condition_non_detected=False
    )
    trials_clean_nondet = generate_trials(
        "clean", n_per_regime, REGIME_SEEDS["clean"] + 500, corridor, condition_non_detected=True
    )
    trials_misspec = generate_trials(
        "misspecified", n_per_regime, REGIME_SEEDS["misspecified"], corridor, condition_non_detected=True
    )
    trials_corrupt = generate_trials(
        "corrupted", n_per_regime, REGIME_SEEDS["corrupted"], corridor, condition_non_detected=True
    )
    trials_null = generate_trials(
        "scrambled_null", n_per_regime, REGIME_SEEDS["scrambled_null"], corridor, condition_non_detected=True
    )

    summary: dict[str, Any] = {
        "meta": {
            "n_per_regime": n_per_regime,
            "total_planted_and_null_trials": 4 * n_per_regime,
            "smc_particles": smc_particles,
            "arc_length_km": round(corridor.arc_length_km, 3),
            "corridor_area_km2": round(eng_a.total_area_km2, 1),
            "regime_seeds": REGIME_SEEDS,
        },
        "regime1_clean_ablation_engineA": {},
        "regime1_clean_3engines": {},
        "regime2_misspecified_3engines": {},
        "regime3_corrupted_3engines": {},
        "regime3_corrupted_by_observable": {},
        "regime4_scrambled_null": {},
    }

    # --- Regime 1: Full 10-subset ablation with Engine A ---
    clean_all6_scores: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for sub_name, active in ABLATION_SUBSETS.items():
        tr_list = trials_clean_nondet if "Sonar" in active else trials_clean_uncond
        res_a = [
            eng_a.infer(tr.obs, active, tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
            for tr in tr_list
        ]
        summary["regime1_clean_ablation_engineA"][sub_name] = summarize_results(res_a)
        if sub_name == "All_6":
            clean_all6_scores["GridExact"] = (
                np.array([r.chi2_min for r in res_a]),
                np.array([-r.log_evidence for r in res_a]),
            )

    # --- Regime 1: 3-engine head-to-head on 4 key subsets ---
    key_subsets_r1 = ("BTO+BFO+Fuel+Drift+Sonar", "BTO+Hydro", "All_no_Sonar", "All_6")
    for sub_name in key_subsets_r1:
        active = ABLATION_SUBSETS[sub_name]
        tr_list = trials_clean_nondet if "Sonar" in active else trials_clean_uncond
        res_a = [
            eng_a.infer(tr.obs, active, tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
            for tr in tr_list
        ]
        res_b = run_smc_parallel(tr_list, active, smc_particles, workers)
        res_c = [
            eng_c.infer(tr.obs, active, tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
            for tr in tr_list
        ]
        summary["regime1_clean_3engines"][sub_name] = {
            "GridExact": summarize_results(res_a),
            "TemperedSMC": summarize_results(res_b),
            "RobustStudentT": summarize_results(res_c),
        }
        if sub_name == "All_6":
            clean_all6_scores["TemperedSMC"] = (
                np.array([r.chi2_min for r in res_b]),
                np.array([-r.log_evidence for r in res_b]),
            )
            clean_all6_scores["RobustStudentT"] = (
                np.array([r.chi2_min for r in res_c]),
                np.array([-r.log_evidence for r in res_c]),
            )

    # --- Regime 2: Correlated Model Misspecification (3 engines) ---
    for sub_name in ("BTO+BFO+Fuel+Drift+Sonar", "All_no_Sonar", "All_6"):
        active = ABLATION_SUBSETS[sub_name]
        res_a = [
            eng_a.infer(tr.obs, active, tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
            for tr in trials_misspec
        ]
        res_b = run_smc_parallel(trials_misspec, active, smc_particles, workers)
        res_c = [
            eng_c.infer(tr.obs, active, tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
            for tr in trials_misspec
        ]
        summary["regime2_misspecified_3engines"][sub_name] = {
            "GridExact": summarize_results(res_a),
            "TemperedSMC": summarize_results(res_b),
            "RobustStudentT": summarize_results(res_c),
        }

    # --- Regime 3: Single-Observable Corruption (3 engines + per-observable breakdown) ---
    for sub_name in ("All_no_Sonar", "All_6"):
        active = ABLATION_SUBSETS[sub_name]
        res_a = [
            eng_a.infer(tr.obs, active, tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
            for tr in trials_corrupt
        ]
        res_b = run_smc_parallel(trials_corrupt, active, smc_particles, workers)
        res_c = [
            eng_c.infer(tr.obs, active, tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
            for tr in trials_corrupt
        ]
        summary["regime3_corrupted_3engines"][sub_name] = {
            "GridExact": summarize_results(res_a),
            "TemperedSMC": summarize_results(res_b),
            "RobustStudentT": summarize_results(res_c),
        }
        if sub_name == "All_6":
            by_obs: dict[str, Any] = {}
            for obs_name in ("BTO", "BFO", "Fuel", "Hydro", "Drift"):
                idxs = [i for i, tr in enumerate(trials_corrupt) if tr.corrupted_observable == obs_name]
                by_obs[obs_name] = {
                    "GridExact": summarize_results([res_a[i] for i in idxs]),
                    "TemperedSMC": summarize_results([res_b[i] for i in idxs]),
                    "RobustStudentT": summarize_results([res_c[i] for i in idxs]),
                }
            summary["regime3_corrupted_by_observable"] = by_obs

    # --- Regime 4: Scrambled-Observable Null Controls (All_6, 3 engines) ---
    active_all6 = ABLATION_SUBSETS["All_6"]
    null_a = [
        eng_a.infer(tr.obs, active_all6, tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
        for tr in trials_null
    ]
    null_b = run_smc_parallel(trials_null, active_all6, smc_particles, workers)
    null_c = [
        eng_c.infer(tr.obs, active_all6, tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
        for tr in trials_null
    ]
    for ename, nres in (("GridExact", null_a), ("TemperedSMC", null_b), ("RobustStudentT", null_c)):
        null_chi2 = np.array([r.chi2_min for r in nres])
        null_neg_logz = np.array([-r.log_evidence for r in nres])
        clean_chi2, clean_neg_logz = clean_all6_scores[ename]
        auc_chi2, tpr_chi2 = compute_roc_auc(null_chi2, clean_chi2)
        auc_logz, tpr_logz = compute_roc_auc(null_neg_logz, clean_neg_logz)
        stats = summarize_results(nres)
        stats.update(
            {
                "null_rejection_auc_chi2": round(auc_chi2, 4),
                "null_rejection_tpr_at_5fpr_chi2": round(tpr_chi2, 4),
                "null_rejection_auc_neg_logZ": round(auc_logz, 4),
                "null_rejection_tpr_at_5fpr_neg_logZ": round(tpr_logz, 4),
            }
        )
        summary["regime4_scrambled_null"][ename] = stats

    # Compute deterministic content hash (excluding runtime_sec)
    canonical = json.dumps(summary, sort_keys=True, separators=(",", ":")).encode("utf-8")
    summary["determinism_sha256"] = hashlib.sha256(canonical).hexdigest()
    summary["runtime_sec"] = round(time.perf_counter() - t0, 2)

    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(summary, indent=2) + "\n")

    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Run MH370 multi-observable Bayesian fusion benchmark.")
    parser.add_argument("--n-per-regime", type=int, default=1000)
    parser.add_argument("--smc-particles", type=int, default=600)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--output", type=Path, default=Path("results/benchmark_summary.json"))
    args = parser.parse_args()
    res = run_benchmark(
        n_per_regime=args.n_per_regime,
        smc_particles=args.smc_particles,
        workers=args.workers,
        output_path=args.output,
    )
    print(f"Benchmark completed in {res['runtime_sec']}s | sha256={res['determinism_sha256']}")


if __name__ == "__main__":
    main()
