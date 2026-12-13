"""Regression tests for ASSUMPTIONS.md counterexamples and exact determinism."""

from __future__ import annotations

import numpy as np

from mh370_fusion.benchmark import compute_roc_auc, run_benchmark
from mh370_fusion.engines import GridExactFusion, RobustStudentTFusion, build_grid_cache
from mh370_fusion.geodesy import ArcCorridor
from mh370_fusion.observables import (
    Observation,
    SIGMA_BTO_EFF_US,
    SIGMA_FUEL_KM,
    predict_bfo_and_sigma,
    predict_bto_us,
    predict_drift,
    predict_fuel_km,
    predict_hydro,
)


def test_exact_benchmark_determinism():
    """Two independent runs with identical arguments must produce identical SHA-256 hashes."""
    r1 = run_benchmark(n_per_regime=4, smc_particles=120, workers=1)
    r2 = run_benchmark(n_per_regime=4, smc_particles=120, workers=1)
    assert r1["determinism_sha256"] == r2["determinism_sha256"]


def test_roc_auc_exactness():
    pos = np.array([10.0, 12.0, 15.0, 20.0])
    neg = np.array([1.0, 2.0, 3.0, 4.0])
    auc, tpr = compute_roc_auc(pos, neg)
    assert auc == 1.0
    assert tpr == 1.0


def test_roc_auc_tied_scores_regression():
    """R2 regression test: tied scores must use average ranks so identical arrays yield AUC == 0.5."""
    pos = np.array([5.0, 5.0, 5.0, 5.0])
    neg = np.array([5.0, 5.0, 5.0, 5.0])
    auc, _ = compute_roc_auc(pos, neg)
    assert auc == 0.5

    # Partial ties: pos=[1, 2, 2, 3], neg=[2, 2] -> 2 wins (3>2, 3>2), 4 ties (2==2), 2 losses (1<2, 1<2) => 0.5
    auc_partial, _ = compute_roc_auc(np.array([1.0, 2.0, 2.0, 3.0]), np.array([2.0, 2.0]))
    assert auc_partial == 0.5


def test_bfo_fuel_opposite_gradient_signs():
    """Verify BFO increases while Fuel decreases northward along 7th arc (Assumption 1 proof)."""
    corridor = ArcCorridor.build()
    s = np.array([0.0, corridor.arc_length_km])
    lat, lon = corridor.arc_point(s)
    bfo, _, _ = predict_bfo_and_sigma(lat, lon)
    fuel = predict_fuel_km(lat, lon)
    assert bfo[1] > bfo[0]
    assert fuel[1] < fuel[0]


def test_overconfident_sonar_induces_bias_on_searched_zone_survivor():
    """Assumption 4 regression: overconfident eta=0.99 degrades accuracy on a searched-zone survivor."""
    corridor = ArcCorridor.build()
    cache = build_grid_cache(corridor)
    # Site inside searched zone at -36.0S, d_perp=0
    s_t, dp_t = 580.0, 0.0
    lat_t, lon_t = [float(x) for x in corridor.s_dperp_to_latlon(s_t, dp_t)]
    bto0 = float(predict_bto_us(np.array(lat_t), np.array(lon_t), corridor))
    bfo0, _, _ = [float(x) for x in predict_bfo_and_sigma(np.array(lat_t), np.array(lon_t))]
    fuel0 = float(predict_fuel_km(np.array(lat_t), np.array(lon_t)))
    az0, dt0 = [float(x) for x in predict_hydro(np.array(lat_t), np.array(lon_t))]
    dt_dr0, lat_dr0 = [float(x) for x in predict_drift(np.array(lat_t), np.array(lon_t))]
    obs = Observation(bto0, bfo0, fuel0, az0, dt0, dt_dr0, lat_dr0, sonar_non_detected=True)

    active = ("BTO", "BFO", "Fuel", "Drift", "Sonar")
    r_ignore = GridExactFusion(corridor, cache, sonar_eta=0.0).infer(obs, active, lat_t, lon_t, s_t, dp_t)
    r_overconf = GridExactFusion(corridor, cache, sonar_eta=0.99).infer(obs, active, lat_t, lon_t, s_t, dp_t)
    assert r_overconf.err_mean_km > r_ignore.err_mean_km + 40.0
    assert r_overconf.n_modes >= 2


def test_smc_unimodal_mode_count_regression():
    """Regression test: TemperedSMC must use fixed [0, arc_length] bins so unimodal peaks report n_modes==1."""
    from mh370_fusion.engines import TemperedSMCFusion

    corridor = ArcCorridor.build()
    s_t, dp_t = 1400.0, 5.0
    lat_t, lon_t = [float(x) for x in corridor.s_dperp_to_latlon(s_t, dp_t)]
    bto0 = float(predict_bto_us(np.array(lat_t), np.array(lon_t), corridor))
    bfo0, _, _ = [float(x) for x in predict_bfo_and_sigma(np.array(lat_t), np.array(lon_t))]
    fuel0 = float(predict_fuel_km(np.array(lat_t), np.array(lon_t)))
    az0, dt0 = [float(x) for x in predict_hydro(np.array(lat_t), np.array(lon_t))]
    dt_dr0, lat_dr0 = [float(x) for x in predict_drift(np.array(lat_t), np.array(lon_t))]
    obs = Observation(bto0, bfo0, fuel0, az0, dt0, dt_dr0, lat_dr0, sonar_non_detected=True)

    res = TemperedSMCFusion(corridor, n_particles=400, seed=42).infer(
        obs, ("BTO", "BFO", "Fuel", "Hydro", "Drift", "Sonar"), lat_t, lon_t, s_t, dp_t
    )
    assert res.n_modes == 1
