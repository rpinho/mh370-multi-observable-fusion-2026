"""Unit, calibration, and regression tests for WGS84 geodesy, forward physics, and all 3 fusion engines."""

from __future__ import annotations

import numpy as np
import pytest

from mh370_fusion.geodesy import (
    ArcCorridor,
    angle_diff_deg,
    ecef_to_llh,
    llh_to_ecef,
    slant_range_km,
    vincenty_distance_km,
)
from mh370_fusion.observables import (
    Observation,
    generate_trials,
    predict_bfo_and_sigma,
    predict_bto_us,
    predict_drift,
    predict_fuel_km,
    predict_hydro,
    sonar_p_det,
)
from mh370_fusion.engines import (
    GridExactFusion,
    RobustStudentTFusion,
    TemperedSMCFusion,
    build_grid_cache,
)


@pytest.fixture(scope="module")
def corridor() -> ArcCorridor:
    return ArcCorridor.build()


@pytest.fixture(scope="module")
def grid_cache(corridor: ArcCorridor):
    return build_grid_cache(corridor)


def test_wgs84_ecef_roundtrip():
    lats = np.array([-40.0, -34.5, -25.0, 0.0, 6.5])
    lons = np.array([86.0, 93.0, 100.0, 64.5, 96.3])
    hs = np.array([0.0, 0.0, 0.0, 35786.0, 10.0])
    ecef = llh_to_ecef(lats, lons, hs)
    lat2, lon2, h2 = ecef_to_llh(ecef)
    assert np.allclose(lats, lat2, atol=1e-9)
    assert np.allclose(lons, lon2, atol=1e-9)
    assert np.allclose(hs, h2, atol=1e-6)


def test_7th_arc_constant_slant_range_and_roundtrip(corridor: ArcCorridor):
    s_test = np.linspace(0.0, corridor.arc_length_km, 50)
    lat, lon = corridor.arc_point(s_test)
    r = slant_range_km(lat, lon)
    # Constant slant range along nominal 7th arc to < 1e-4 km (10 cm)
    assert np.max(np.abs(r - corridor.r7_km)) < 1e-4
    # Exact WGS84 arc length from 25S to 40S is ~2430 km
    assert 2400.0 < corridor.arc_length_km < 2460.0

    # Roundtrip (s, d_perp) -> (lat, lon) -> (s, d_perp)
    dp_test = np.linspace(-100.0, 100.0, 50)
    lat2, lon2 = corridor.s_dperp_to_latlon(s_test, dp_test)
    s_rec, dp_rec = corridor.latlon_to_s_dperp(lat2, lon2)
    assert np.max(np.abs(s_rec - s_test)) < 0.5
    assert np.max(np.abs(dp_rec - dp_test)) < 0.5


def test_vincenty_distance_properties():
    assert float(vincenty_distance_km(-34.5, 93.0, -34.5, 93.0)) == 0.0
    d_lat = float(vincenty_distance_km(-34.0, 93.0, -35.0, 93.0))
    assert 110.8 < d_lat < 111.1
    d12 = float(vincenty_distance_km(-34.89, 114.15, -34.5, 93.0))
    d21 = float(vincenty_distance_km(-34.5, 93.0, -34.89, 114.15))
    assert abs(d12 - d21) < 1e-9


def test_angle_diff_wraparound():
    assert abs(float(angle_diff_deg(1.0, 359.0)) - 2.0) < 1e-12
    assert abs(float(angle_diff_deg(359.0, 1.0)) + 2.0) < 1e-12


def test_forward_physics_sanity(corridor: ArcCorridor):
    s_vals = np.linspace(0.0, corridor.arc_length_km, 25)
    lat, lon = corridor.arc_point(s_vals)

    bto = predict_bto_us(lat, lon, corridor)
    assert np.max(np.abs(bto)) < 1e-3

    bfo, bfo_sig, _ = predict_bfo_and_sigma(lat, lon)
    assert (np.max(bfo) - np.min(bfo)) > 20.0
    # L-band Doppler marginal sigma (including 12 m/s wind + 6 m/s vertical rate) is ~40-43 Hz
    assert np.all((bfo_sig > 35.0) & (bfo_sig < 50.0))

    fuel = predict_fuel_km(lat, lon)
    assert np.all((fuel > 3000.0) & (fuel < 6000.0))

    az1, dt12 = predict_hydro(lat, lon)
    assert np.all((az1 >= 0.0) & (az1 < 360.0))
    assert (np.max(dt12) - np.min(dt12)) > 500.0

    d_time, d_lat = predict_drift(lat, lon)
    assert np.all(np.diff(d_time) < 0.0)
    assert np.all(np.diff(d_lat) > 0.0)

    p_searched = float(sonar_p_det(np.array(-36.0), np.array(0.0)))
    p_holiday = float(sonar_p_det(np.array(-35.0), np.array(-12.0)))
    p_unsearched = float(sonar_p_det(np.array(-28.0), np.array(0.0)))
    assert p_searched > 0.85
    assert p_holiday < 0.35
    assert p_unsearched < 0.01


def test_grid_vs_smc_agreement_log_evidence_and_mean(corridor: ArcCorridor, grid_cache):
    """Regression test: Grid and TemperedSMC both normalize the prior to 1; log Z must agree directly."""
    trials = generate_trials("clean", n_trials=5, seed=101, corridor=corridor, condition_non_detected=True)
    eng_a = GridExactFusion(corridor, grid_cache)
    eng_b = TemperedSMCFusion(corridor, n_particles=800, seed=555)

    for idx, tr in enumerate(trials):
        res_a = eng_a.infer(
            tr.obs, ("BTO", "BFO", "Fuel", "Hydro", "Drift", "Sonar"),
            tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km,
        )
        res_b = eng_b.infer(
            tr.obs, ("BTO", "BFO", "Fuel", "Hydro", "Drift", "Sonar"),
            tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km, trial_seed_offset=idx,
        )
        mean_diff = float(vincenty_distance_km(res_a.mean_lat, res_a.mean_lon, res_b.mean_lat, res_b.mean_lon))
        assert mean_diff < 6.0, f"Grid vs SMC mean mismatch: {mean_diff:.2f} km"
        # Both engines normalize prior to integral 1, so log_evidence matches directly within ~1.0 nat
        assert abs(res_a.log_evidence - res_b.log_evidence) < 1.5, (
            f"Log-evidence mismatch: grid={res_a.log_evidence:.2f} vs smc={res_b.log_evidence:.2f}"
        )


def test_robust_engine_spike_vs_mass_on_hydro_corruption(corridor: ArcCorridor, grid_cache):
    """Regression test for Heavy-Tail Spike-vs-Mass phenomenon on 12-sigma Hydro corruption.

    When high-precision Hydro is corrupted by 12-sigma, Engine A (Gaussian) fails completely
    (err_mean > 120 km, in_hpd90=False). Engine C (Student-t) keeps posterior mass and
    90% HPD on the true consensus hill (err_mean < 65 km, in_hpd90=True), even when the
    pointwise MAP can jump to the narrow Hydro needle spike.
    """
    s_true, dp_true = 1400.0, 5.0
    lat_t, lon_t = corridor.s_dperp_to_latlon(s_true, dp_true)
    lat_t, lon_t = float(lat_t), float(lon_t)

    bto = float(predict_bto_us(np.array(lat_t), np.array(lon_t), corridor))
    bfo, _, _ = predict_bfo_and_sigma(np.array(lat_t), np.array(lon_t))
    fuel = float(predict_fuel_km(np.array(lat_t), np.array(lon_t)))
    az1, dt12 = predict_hydro(np.array(lat_t), np.array(lon_t))
    d_time, d_lat = predict_drift(np.array(lat_t), np.array(lon_t))

    obs_corrupt = Observation(
        bto_us=bto,
        bfo_hz=float(bfo),
        fuel_km=fuel,
        ha01_az_deg=float((float(az1) + 12.0 * 0.60) % 360.0),
        dt12_s=float(dt12) + 12.0 * 8.0,
        drift_time_days=float(d_time),
        drift_lat_deg=float(d_lat),
        sonar_non_detected=True,
    )
    active = ("BTO", "BFO", "Fuel", "Hydro", "Drift")
    res_a = GridExactFusion(corridor, grid_cache).infer(obs_corrupt, active, lat_t, lon_t, s_true, dp_true)
    res_c = RobustStudentTFusion(corridor, grid_cache).infer(obs_corrupt, active, lat_t, lon_t, s_true, dp_true)

    assert res_a.err_mean_km > 120.0
    assert not res_a.in_hpd90
    assert res_c.err_mean_km < 65.0
    assert res_c.in_hpd90


def test_robust_engine_survives_10sigma_bto_corruption(corridor: ArcCorridor, grid_cache):
    """When BTO has a 10-sigma clock glitch while Hydro+BFO+Fuel+Drift are clean, Engine C recovers <10 km."""
    s_true, dp_true = 1400.0, 5.0
    lat_t, lon_t = corridor.s_dperp_to_latlon(s_true, dp_true)
    lat_t, lon_t = float(lat_t), float(lon_t)

    bto = float(predict_bto_us(np.array(lat_t), np.array(lon_t), corridor))
    bfo, _, _ = predict_bfo_and_sigma(np.array(lat_t), np.array(lon_t))
    fuel = float(predict_fuel_km(np.array(lat_t), np.array(lon_t)))
    az1, dt12 = predict_hydro(np.array(lat_t), np.array(lon_t))
    d_time, d_lat = predict_drift(np.array(lat_t), np.array(lon_t))

    obs_corrupt = Observation(
        bto_us=bto + 10.0 * 38.3,
        bfo_hz=float(bfo),
        fuel_km=fuel,
        ha01_az_deg=float(az1),
        dt12_s=float(dt12),
        drift_time_days=float(d_time),
        drift_lat_deg=float(d_lat),
        sonar_non_detected=True,
    )
    active = ("BTO", "BFO", "Fuel", "Hydro", "Drift")
    res_a = GridExactFusion(corridor, grid_cache).infer(obs_corrupt, active, lat_t, lon_t, s_true, dp_true)
    res_c = RobustStudentTFusion(corridor, grid_cache).infer(obs_corrupt, active, lat_t, lon_t, s_true, dp_true)

    assert res_a.err_map_km > 50.0
    assert res_c.err_map_km < 5.0
    assert res_c.err_mean_km < res_a.err_mean_km * 0.65
    assert res_c.in_hpd90


def test_clean_90pct_hpd_calibration_100_trials(corridor: ArcCorridor, grid_cache):
    """Engine A must achieve calibrated ~90% empirical HPD coverage on 100 clean synthetic trials."""
    trials = generate_trials("clean", n_trials=100, seed=777, corridor=corridor, condition_non_detected=True)
    eng_a = GridExactFusion(corridor, grid_cache)
    hits = [
        eng_a.infer(
            tr.obs, ("BTO", "BFO", "Fuel", "Hydro", "Drift", "Sonar"),
            tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km,
        ).in_hpd90
        for tr in trials
    ]
    cov = float(np.mean(hits))
    # 99% binomial interval for N=100, p=0.90 is [0.81, 0.97]
    assert 0.81 <= cov <= 0.98, f"Uncalibrated 90% HPD coverage: {cov:.3f}"
