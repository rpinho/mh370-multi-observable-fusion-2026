"""Numerical proofs and concrete counterexamples for ASSUMPTIONS.md."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.special import logsumexp

from .engines import GridExactFusion, RobustStudentTFusion, build_grid_cache
from .geodesy import ArcCorridor, vincenty_distance_km
from .observables import (
    Observation,
    SIGMA_BTO_EFF_US,
    SIGMA_DRIFT_LAT_DEG,
    SIGMA_DRIFT_TIME_DAYS,
    SIGMA_FUEL_KM,
    SIGMA_HA01_AZ_DEG,
    SIGMA_DT12_S,
    compute_log_likelihood_and_chi2,
    generate_trials,
    predict_bfo_and_sigma,
    predict_bto_us,
    predict_drift,
    predict_fuel_km,
    predict_hydro,
    sonar_p_det,
)


def _huber_logpdf_1d(r: np.ndarray, sigma: np.ndarray | float, k: float = 1.5) -> np.ndarray:
    z = np.abs(r / sigma)
    quad = -0.5 * z * z
    lin = -k * (z - 0.5 * k)
    return np.where(z <= k, quad, lin)


def run_assumptions_suite(output_path: Path | None = None) -> dict:
    corridor = ArcCorridor.build()
    cache = build_grid_cache(corridor)
    out: dict = {}

    # 1. INDEPENDENCE OF OBSERVABLES (BTO+BFO+Fuel under rho_true = 0.80)
    rng = np.random.default_rng(91001)
    n_ind = 500
    rho_true = 0.80
    eng_indep = GridExactFusion(corridor, cache, rho_bfo_fuel=0.0)
    eng_corr = GridExactFusion(corridor, cache, rho_bfo_fuel=0.80)
    cov_indep, cov_corr, area_indep, area_corr = [], [], [], []
    for _ in range(n_ind):
        s = float(rng.uniform(0.0, corridor.arc_length_km))
        dp = float(rng.uniform(-100.0, 100.0))
        lat_a, lon_a = corridor.s_dperp_to_latlon(s, dp)
        lat, lon = float(lat_a), float(lon_a)
        bto = float(predict_bto_us(np.array(lat), np.array(lon), corridor))
        bfo, bfo_sig, _ = predict_bfo_and_sigma(np.array(lat), np.array(lon))
        fuel = float(predict_fuel_km(np.array(lat), np.array(lon)))
        z1, z2 = float(rng.normal()), float(rng.normal())
        e1 = z1
        e2 = rho_true * z1 + np.sqrt(1.0 - rho_true**2) * z2
        obs = Observation(
            bto_us=bto + float(rng.normal(0.0, SIGMA_BTO_EFF_US)),
            bfo_hz=float(bfo) + float(bfo_sig) * e1,
            fuel_km=fuel + SIGMA_FUEL_KM * e2,
            ha01_az_deg=0.0,
            dt12_s=0.0,
            drift_time_days=400.0,
            drift_lat_deg=-21.0,
        )
        ra = eng_indep.infer(obs, ("BTO", "BFO", "Fuel"), lat, lon, s, dp)
        rb = eng_corr.infer(obs, ("BTO", "BFO", "Fuel"), lat, lon, s, dp)
        cov_indep.append(ra.in_hpd90)
        cov_corr.append(rb.in_hpd90)
        area_indep.append(ra.hpd90_area_km2)
        area_corr.append(rb.hpd90_area_km2)

    out["assumption1_independence"] = {
        "rho_true": rho_true,
        "n_trials": n_ind,
        "naive_indep_hpd90_coverage": round(float(np.mean(cov_indep)), 4),
        "exact_corr_hpd90_coverage": round(float(np.mean(cov_corr)), 4),
        "naive_indep_mean_area_km2": round(float(np.mean(area_indep)), 1),
        "exact_corr_mean_area_km2": round(float(np.mean(area_corr)), 1),
    }

    # 2. HEAVY-TAIL OUTLIER DOMINANCE (Gaussian vs Huber vs Student-t under 12-sigma Fuel vs 12-sigma Hydro)
    s_t, dp_t = 1400.0, 5.0
    lat_t, lon_t = [float(x) for x in corridor.s_dperp_to_latlon(s_t, dp_t)]
    bto0 = float(predict_bto_us(np.array(lat_t), np.array(lon_t), corridor))
    bfo0, bfo_s0, _ = [float(x) for x in predict_bfo_and_sigma(np.array(lat_t), np.array(lon_t))]
    fuel0 = float(predict_fuel_km(np.array(lat_t), np.array(lon_t)))
    az0, dt0 = [float(x) for x in predict_hydro(np.array(lat_t), np.array(lon_t))]
    dt_dr0, lat_dr0 = [float(x) for x in predict_drift(np.array(lat_t), np.array(lon_t))]

    def _eval_huber(obs_obj: Observation) -> tuple[float, float]:
        ll = (
            _huber_logpdf_1d(obs_obj.bto_us - cache.bto_us, SIGMA_BTO_EFF_US)
            + _huber_logpdf_1d(obs_obj.bfo_hz - cache.bfo_hz, cache.bfo_sigma_hz)
            + _huber_logpdf_1d(obs_obj.fuel_km - cache.fuel_km, SIGMA_FUEL_KM)
            + _huber_logpdf_1d(((obs_obj.ha01_az_deg - cache.ha01_az_deg + 180.0) % 360.0) - 180.0, SIGMA_HA01_AZ_DEG)
            + _huber_logpdf_1d(obs_obj.dt12_s - cache.dt12_s, SIGMA_DT12_S)
            + _huber_logpdf_1d(obs_obj.drift_time_days - cache.drift_time_days, SIGMA_DRIFT_TIME_DAYS)
            + _huber_logpdf_1d(obs_obj.drift_lat_deg - cache.drift_lat_deg, SIGMA_DRIFT_LAT_DEG)
        )
        log_m = ll + np.log(cache.cell_area_km2)
        p = np.exp(log_m - logsumexp(log_m))
        ms = float(np.sum(p * cache.s_km))
        mdp = float(np.sum(p * cache.d_perp_km))
        mlat, mlon = corridor.s_dperp_to_latlon(ms, mdp)
        idx = int(np.argmax(ll))
        i, j = divmod(idx, ll.shape[1])
        plat, plon = float(cache.lat[i, j]), float(cache.lon[i, j])
        return (
            round(float(vincenty_distance_km(mlat, mlon, lat_t, lon_t)), 2),
            round(float(vincenty_distance_km(plat, plon, lat_t, lon_t)), 2),
        )

    obs_bto_out = Observation(bto0 + 12.0 * SIGMA_BTO_EFF_US, bfo0, fuel0, az0, dt0, dt_dr0, lat_dr0)
    obs_hydro_out = Observation(bto0, bfo0, fuel0, (az0 + 12.0 * SIGMA_HA01_AZ_DEG) % 360.0, dt0 + 12.0 * SIGMA_DT12_S, dt_dr0, lat_dr0)
    eng_g = GridExactFusion(corridor, cache)
    eng_t = RobustStudentTFusion(corridor, cache)
    act = ("BTO", "BFO", "Fuel", "Hydro", "Drift")

    out["assumption2_heavy_tail_dominance"] = {
        "bto_12sigma_outlier": {
            "Gaussian_err_mean_map_km": [round(eng_g.infer(obs_bto_out, act, lat_t, lon_t, s_t, dp_t).err_mean_km, 2),
                                         round(eng_g.infer(obs_bto_out, act, lat_t, lon_t, s_t, dp_t).err_map_km, 2)],
            "Huber_k1.5_err_mean_map_km": list(_eval_huber(obs_bto_out)),
            "StudentT_nu3_err_mean_map_km": [round(eng_t.infer(obs_bto_out, act, lat_t, lon_t, s_t, dp_t).err_mean_km, 2),
                                             round(eng_t.infer(obs_bto_out, act, lat_t, lon_t, s_t, dp_t).err_map_km, 2)],
        },
        "hydro_12sigma_outlier_spike_vs_mass": {
            "Gaussian_err_mean_map_km": [round(eng_g.infer(obs_hydro_out, act, lat_t, lon_t, s_t, dp_t).err_mean_km, 2),
                                         round(eng_g.infer(obs_hydro_out, act, lat_t, lon_t, s_t, dp_t).err_map_km, 2)],
            "Huber_k1.5_err_mean_map_km": list(_eval_huber(obs_hydro_out)),
            "StudentT_nu3_err_mean_map_km": [round(eng_t.infer(obs_hydro_out, act, lat_t, lon_t, s_t, dp_t).err_mean_km, 2),
                                             round(eng_t.infer(obs_hydro_out, act, lat_t, lon_t, s_t, dp_t).err_map_km, 2)],
        },
    }

    # 3. PRIOR SENSITIVITY (Uniform vs South-biased N(-37, 2.5^2) vs North-biased N(-28, 2.5^2))
    obs_clean = Observation(bto0, bfo0, fuel0, az0, dt0, dt_dr0, lat_dr0)
    prior_shifts = {}
    for sub_name, active in (("BTO+BFO+Fuel+Drift", ("BTO", "BFO", "Fuel", "Drift")), ("All_6", ("BTO", "BFO", "Fuel", "Hydro", "Drift", "Sonar"))):
        ll, _, _ = compute_log_likelihood_and_chi2(obs_clean, cache, active)
        means = {}
        for pname, log_p in (
            ("uniform", np.zeros_like(ll)),
            ("south_prior_37S", -0.5 * ((cache.lat - (-37.0)) / 2.5) ** 2),
            ("north_prior_28S", -0.5 * ((cache.lat - (-28.0)) / 2.5) ** 2),
        ):
            lm = ll + log_p + np.log(cache.cell_area_km2)
            p = np.exp(lm - logsumexp(lm))
            ms = float(np.sum(p * cache.s_km))
            mdp = float(np.sum(p * cache.d_perp_km))
            mlat, mlon = corridor.s_dperp_to_latlon(ms, mdp)
            means[pname] = (float(mlat), float(mlon))
        shift_s_n = float(vincenty_distance_km(means["south_prior_37S"][0], means["south_prior_37S"][1],
                                               means["north_prior_28S"][0], means["north_prior_28S"][1]))
        prior_shifts[sub_name] = {
            "south_vs_north_posterior_mean_shift_km": round(shift_s_n, 2),
            "uniform_err_km": round(float(vincenty_distance_km(means["uniform"][0], means["uniform"][1], lat_t, lon_t)), 2),
            "south_prior_err_km": round(float(vincenty_distance_km(means["south_prior_37S"][0], means["south_prior_37S"][1], lat_t, lon_t)), 2),
            "north_prior_err_km": round(float(vincenty_distance_km(means["north_prior_28S"][0], means["north_prior_28S"][1], lat_t, lon_t)), 2),
        }
    out["assumption3_prior_sensitivity"] = prior_shifts

    # 4. SONAR-COMPLETENESS WEIGHTING BIAS (eta_true = 0.65, sweep eta_model in {0.0, 0.50, 0.65, 0.80, 0.95, 0.99})
    # Draw 400 sites conditioned on non-detection with eta_true=0.65 AND inside the searched lat range [-39.5, -32.0]
    rng4 = np.random.default_rng(94004)
    trials_sonar = []
    while len(trials_sonar) < 400:
        tr_batch = generate_trials("misspecified", 100, int(rng4.integers(1, 10**7)), corridor, condition_non_detected=True)
        for tr in tr_batch:
            if -39.5 <= tr.true_lat <= -32.0 and abs(tr.true_dperp_km) <= 45.0:
                trials_sonar.append(tr)
                if len(trials_sonar) >= 400:
                    break

    sonar_sweep = {}
    for eta_m in (0.0, 0.50, 0.65, 0.80, 0.95, 0.99):
        eng_s = GridExactFusion(corridor, cache, sonar_eta=eta_m)
        res_s = [
            eng_s.infer(tr.obs, ("BTO", "BFO", "Fuel", "Drift", "Sonar"),
                        tr.true_lat, tr.true_lon, tr.true_s_km, tr.true_dperp_km)
            for tr in trials_sonar
        ]
        sonar_sweep[f"eta_{eta_m:.2f}"] = {
            "hpd90_coverage": round(float(np.mean([r.in_hpd90 for r in res_s])), 4),
            "rmse_mean_km": round(float(np.sqrt(np.mean([r.err_mean_km**2 for r in res_s]))), 2),
            "rmse_map_km": round(float(np.sqrt(np.mean([r.err_map_km**2 for r in res_s]))), 2),
            "frac_multimodal": round(float(np.mean([r.n_modes >= 2 for r in res_s])), 4),
        }
    out["assumption4_sonar_completeness_bias"] = {
        "eta_true": 0.65,
        "n_searched_zone_trials": len(trials_sonar),
        "subset": "BTO+BFO+Fuel+Drift+Sonar",
        "sweep": sonar_sweep,
    }

    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(out, indent=2) + "\n")
    return out


if __name__ == "__main__":
    res = run_assumptions_suite(Path("results/assumptions_experiments.json"))
    print(json.dumps(res, indent=2))
