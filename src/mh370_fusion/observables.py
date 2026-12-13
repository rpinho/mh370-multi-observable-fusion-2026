"""Forward physics models, log-likelihoods, and synthetic generator for 6 MH370 observables."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence
import numpy as np
from scipy.special import gammaln

from .geodesy import (
    ArcCorridor,
    SAT_VEL_ECEF_M_S,
    SPEED_OF_LIGHT_KM_S,
    angle_diff_deg,
    enu_basis_ecef,
    initial_bearing_deg,
    los_unit_vector_ecef,
    slant_range_km,
    vincenty_distance_km,
)

# Physical constants for forward models
F0_HZ = 1.6465e9
C_M_S = SPEED_OF_LIGHT_KM_S * 1000.0
TURN_1825_LAT = 6.5
TURN_1825_LON = 96.3
HA01_LAT, HA01_LON = -34.89, 114.15
HA08_LAT, HA08_LON = -7.30, 72.40
C_SOFAR_KM_S = 1.480

# Nominal noise & nuisance scales (FREEZE.md Section 2)
SIGMA_BTO_MEAS_US = 29.0
SIGMA_BTO_BIAS_US = 25.0
SIGMA_BTO_EFF_US = float(np.hypot(SIGMA_BTO_MEAS_US, SIGMA_BTO_BIAS_US))

SIGMA_BFO_MEAS_HZ = 4.0
SIGMA_BFO_OSC_HZ = 5.0
SIGMA_VZ_M_S = 6.0
SIGMA_WIND_M_S = 12.0
NOMINAL_VG_M_S = 240.0
NOMINAL_VZ_M_S = -5.0

SIGMA_FUEL_KM = 180.0
RHO_BFO_FUEL_NOMINAL = 0.50

SIGMA_HA01_AZ_DEG = 0.60
SIGMA_DT12_S = 8.0

SIGMA_DRIFT_TIME_DAYS = 55.0
SIGMA_DRIFT_LAT_DEG = 2.2

SONAR_ETA_NOMINAL = 0.95
SONAR_ETA_ROBUST = 0.80

ALL_OBSERVABLES = ("BTO", "BFO", "Fuel", "Hydro", "Drift", "Sonar")

ABLATION_SUBSETS: dict[str, tuple[str, ...]] = {
    "BTO_only": ("BTO",),
    "BTO+BFO": ("BTO", "BFO"),
    "BTO+BFO+Fuel": ("BTO", "BFO", "Fuel"),
    "BTO+BFO+Fuel+Drift": ("BTO", "BFO", "Fuel", "Drift"),
    "BTO+BFO+Fuel+Drift+Sonar": ("BTO", "BFO", "Fuel", "Drift", "Sonar"),
    "Hydro_only": ("Hydro",),
    "BTO+Hydro": ("BTO", "Hydro"),
    "BTO+BFO+Fuel+Hydro": ("BTO", "BFO", "Fuel", "Hydro"),
    "All_no_Sonar": ("BTO", "BFO", "Fuel", "Hydro", "Drift"),
    "All_6": ("BTO", "BFO", "Fuel", "Hydro", "Drift", "Sonar"),
}


@dataclass(frozen=True)
class Observation:
    """Single synthetic trial's observed data vector."""

    bto_us: float
    bfo_hz: float
    fuel_km: float
    ha01_az_deg: float
    dt12_s: float
    drift_time_days: float
    drift_lat_deg: float
    sonar_non_detected: bool = True


@dataclass(frozen=True)
class PlantedTrial:
    """Ground truth + generated observation + regime metadata."""

    trial_id: int
    regime: str
    true_lat: float
    true_lon: float
    true_s_km: float
    true_dperp_km: float
    obs: Observation
    corrupted_observable: str | None = None
    corruption_sigma: float = 0.0
    is_scrambled_null: bool = False


def predict_bto_us(lat_deg: np.ndarray, lon_deg: np.ndarray, corridor: ArcCorridor) -> np.ndarray:
    """Predicted BTO (microseconds) relative to nominal 7th-arc slant range R7."""
    r_km = slant_range_km(lat_deg, lon_deg)
    return (2.0e6 / SPEED_OF_LIGHT_KM_S) * (r_km - corridor.r7_km)


def predict_bfo_and_sigma(
    lat_deg: np.ndarray, lon_deg: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Predicted nominal BFO (Hz), marginal std (Hz), and track-wind sensitivity (Hz/(m/s))."""
    # Arrival heading: opposite of bearing from crash site back to 18:25 turn
    back_az = initial_bearing_deg(lat_deg, lon_deg, TURN_1825_LAT, TURN_1825_LON)
    heading_rad = np.deg2rad((back_az + 180.0) % 360.0)
    east, north, up = enu_basis_ecef(lat_deg, lon_deg)
    track_unit = np.sin(heading_rad)[..., None] * east + np.cos(heading_rad)[..., None] * north
    v_ac = NOMINAL_VG_M_S * track_unit + NOMINAL_VZ_M_S * up
    u_los = los_unit_vector_ecef(lat_deg, lon_deg)

    # Doppler shift: positive when moving toward satellite (range decreasing)
    # Using standard sign convention: f_doppler = +(f0/c) * (v_ac - v_sat) . u_los
    v_rel = v_ac - SAT_VEL_ECEF_M_S
    scale = F0_HZ / C_M_S
    bfo_hz = scale * np.sum(v_rel * u_los, axis=-1)

    sens_vz = scale * np.sum(up * u_los, axis=-1)
    sens_wind = scale * np.sum(track_unit * u_los, axis=-1)

    var_bfo = (
        SIGMA_BFO_MEAS_HZ**2
        + SIGMA_BFO_OSC_HZ**2
        + (sens_vz * SIGMA_VZ_M_S) ** 2
        + (sens_wind * SIGMA_WIND_M_S) ** 2
    )
    return bfo_hz, np.sqrt(var_bfo), sens_wind


def predict_fuel_km(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    """Predicted geodesic flight distance (km) from 18:25 UTC turn."""
    return vincenty_distance_km(TURN_1825_LAT, TURN_1825_LON, lat_deg, lon_deg)


def predict_hydro(
    lat_deg: np.ndarray, lon_deg: np.ndarray, c_sofar_km_s: float = C_SOFAR_KM_S
) -> tuple[np.ndarray, np.ndarray]:
    """Predicted (HA01 bearing deg, HA01 - HA08 differential travel time s)."""
    az1 = initial_bearing_deg(HA01_LAT, HA01_LON, lat_deg, lon_deg)
    d1 = vincenty_distance_km(HA01_LAT, HA01_LON, lat_deg, lon_deg)
    d2 = vincenty_distance_km(HA08_LAT, HA08_LON, lat_deg, lon_deg)
    dt12 = (d1 - d2) / c_sofar_km_s
    return az1, dt12


def predict_drift(lat_deg: np.ndarray, lon_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Predicted mean debris arrival time (days) and landing latitude (deg)."""
    lat = np.asarray(lat_deg, dtype=np.float64)
    mean_time = 420.0 + 18.0 * (-32.5 - lat)
    mean_lat = -21.0 + 0.35 * (lat + 32.5)
    return mean_time, mean_lat


def sonar_p_det(
    lat_deg: np.ndarray,
    d_perp_km: np.ndarray,
) -> np.ndarray:
    """Deterministic spatial sonar-completeness map P_det(x) in [0, 0.92] with 3 terrain holidays."""
    lat = np.asarray(lat_deg, dtype=np.float64)
    dp = np.asarray(d_perp_km, dtype=np.float64)

    # Smooth searched corridor: lat in [-39.0, -32.5], |d_perp| <= 40 km
    sig_south = 1.0 / (1.0 + np.exp(-(lat - (-39.0)) / 0.25))
    sig_north = 1.0 / (1.0 + np.exp((lat - (-32.5)) / 0.25))
    sig_perp = 1.0 / (1.0 + np.exp((np.abs(dp) - 40.0) / 4.0))
    base = 0.92 * sig_south * sig_north * sig_perp

    # 3 localized rugged-terrain holidays (depth drops P_det down to ~0.28)
    holidays = [
        (-37.2, 8.0, 0.14, 12.0, 0.68),
        (-35.0, -12.0, 0.14, 12.0, 0.68),
        (-33.4, 15.0, 0.14, 12.0, 0.68),
    ]
    factor = np.ones_like(base)
    for h_lat, h_dp, s_lat, s_dp, depth in holidays:
        g = np.exp(-0.5 * (((lat - h_lat) / s_lat) ** 2 + ((dp - h_dp) / s_dp) ** 2))
        factor = factor * (1.0 - depth * g)

    return np.clip(base * factor, 0.0, 0.95)


@dataclass
class ForwardCache:
    """Precomputed forward predictions on a fixed grid (for ultra-fast vectorized evaluation)."""

    lat: np.ndarray
    lon: np.ndarray
    s_km: np.ndarray
    d_perp_km: np.ndarray
    cell_area_km2: np.ndarray
    bto_us: np.ndarray
    bfo_hz: np.ndarray
    bfo_sigma_hz: np.ndarray
    fuel_km: np.ndarray
    ha01_az_deg: np.ndarray
    dt12_s: np.ndarray
    drift_time_days: np.ndarray
    drift_lat_deg: np.ndarray
    p_det: np.ndarray


def evaluate_forward_all(
    lat: np.ndarray, lon: np.ndarray, s_km: np.ndarray, d_perp_km: np.ndarray, corridor: ArcCorridor
) -> dict[str, np.ndarray]:
    """Compute all 6 observable forward predictions at arbitrary vectorized coordinates."""
    bto = predict_bto_us(lat, lon, corridor)
    bfo, bfo_sig, _ = predict_bfo_and_sigma(lat, lon)
    fuel = predict_fuel_km(lat, lon)
    az1, dt12 = predict_hydro(lat, lon)
    d_time, d_lat = predict_drift(lat, lon)
    p_det = sonar_p_det(lat, d_perp_km)
    return {
        "bto_us": bto,
        "bfo_hz": bfo,
        "bfo_sigma_hz": bfo_sig,
        "fuel_km": fuel,
        "ha01_az_deg": az1,
        "dt12_s": dt12,
        "drift_time_days": d_time,
        "drift_lat_deg": d_lat,
        "p_det": p_det,
    }


def _student_t_logpdf_1d(r: np.ndarray, sigma: np.ndarray | float, nu: float) -> np.ndarray:
    z2 = (r / sigma) ** 2
    const = gammaln(0.5 * (nu + 1.0)) - gammaln(0.5 * nu) - 0.5 * np.log(nu * np.pi) - np.log(sigma)
    return const - 0.5 * (nu + 1.0) * np.log1p(z2 / nu)


def _student_t_logpdf_2d(
    r1: np.ndarray,
    r2: np.ndarray,
    s1: np.ndarray | float,
    s2: np.ndarray | float,
    rho: float,
    nu: float,
) -> np.ndarray:
    z1 = r1 / s1
    z2 = r2 / s2
    omr2 = 1.0 - rho * rho
    quad = (z1 * z1 - 2.0 * rho * z1 * z2 + z2 * z2) / omr2
    log_det_half = np.log(s1) + np.log(s2) + 0.5 * np.log(omr2)
    const = gammaln(0.5 * (nu + 2.0)) - gammaln(0.5 * nu) - np.log(nu * np.pi) - log_det_half
    return const - 0.5 * (nu + 2.0) * np.log1p(quad / nu)


def _gauss_logpdf_1d(r: np.ndarray, sigma: np.ndarray | float) -> np.ndarray:
    z = r / sigma
    return -0.5 * z * z - np.log(sigma) - 0.5 * np.log(2.0 * np.pi)


def _gauss_logpdf_2d(
    r1: np.ndarray,
    r2: np.ndarray,
    s1: np.ndarray | float,
    s2: np.ndarray | float,
    rho: float,
) -> np.ndarray:
    z1 = r1 / s1
    z2 = r2 / s2
    omr2 = 1.0 - rho * rho
    quad = (z1 * z1 - 2.0 * rho * z1 * z2 + z2 * z2) / omr2
    log_det_half = np.log(s1) + np.log(s2) + 0.5 * np.log(omr2)
    return -0.5 * quad - log_det_half - np.log(2.0 * np.pi)


def compute_log_likelihood_and_chi2(
    obs: Observation,
    preds: dict[str, np.ndarray] | ForwardCache,
    active_observables: Sequence[str],
    robust_nu: float | None = None,
    rho_bfo_fuel: float = RHO_BFO_FUEL_NOMINAL,
    sonar_eta: float = SONAR_ETA_NOMINAL,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Compute vectorized (log_likelihood, chi2_statistic, dof) for given active observables.

    If robust_nu is None: exact Gaussian log-likelihood (with joint BFO+Fuel covariance).
    If robust_nu is float (e.g. 3.0): heavy-tailed Student-t log-likelihood per observable group.
    """
    if isinstance(preds, ForwardCache):
        bto = preds.bto_us
        bfo = preds.bfo_hz
        bfo_sig = preds.bfo_sigma_hz
        fuel = preds.fuel_km
        az1 = preds.ha01_az_deg
        dt12 = preds.dt12_s
        d_time = preds.drift_time_days
        d_lat = preds.drift_lat_deg
        p_det = preds.p_det
    else:
        bto = preds["bto_us"]
        bfo = preds["bfo_hz"]
        bfo_sig = preds["bfo_sigma_hz"]
        fuel = preds["fuel_km"]
        az1 = preds["ha01_az_deg"]
        dt12 = preds["dt12_s"]
        d_time = preds["drift_time_days"]
        d_lat = preds["drift_lat_deg"]
        p_det = preds["p_det"]

    active = set(active_observables)
    ll = np.zeros_like(bto, dtype=np.float64)
    chi2 = np.zeros_like(bto, dtype=np.float64)
    dof = 0

    if "BTO" in active:
        r_bto = obs.bto_us - bto
        chi2 += (r_bto / SIGMA_BTO_EFF_US) ** 2
        dof += 1
        if robust_nu is None:
            ll += _gauss_logpdf_1d(r_bto, SIGMA_BTO_EFF_US)
        else:
            ll += _student_t_logpdf_1d(r_bto, SIGMA_BTO_EFF_US, robust_nu)

    has_bfo = "BFO" in active
    has_fuel = "Fuel" in active
    if has_bfo and has_fuel:
        r_bfo = obs.bfo_hz - bfo
        r_fuel = obs.fuel_km - fuel
        z1 = r_bfo / bfo_sig
        z2 = r_fuel / SIGMA_FUEL_KM
        omr2 = 1.0 - rho_bfo_fuel * rho_bfo_fuel
        chi2 += (z1 * z1 - 2.0 * rho_bfo_fuel * z1 * z2 + z2 * z2) / omr2
        dof += 2
        if robust_nu is None:
            ll += _gauss_logpdf_2d(r_bfo, r_fuel, bfo_sig, SIGMA_FUEL_KM, rho_bfo_fuel)
        else:
            ll += _student_t_logpdf_2d(r_bfo, r_fuel, bfo_sig, SIGMA_FUEL_KM, rho_bfo_fuel, robust_nu)
    elif has_bfo:
        r_bfo = obs.bfo_hz - bfo
        chi2 += (r_bfo / bfo_sig) ** 2
        dof += 1
        if robust_nu is None:
            ll += _gauss_logpdf_1d(r_bfo, bfo_sig)
        else:
            ll += _student_t_logpdf_1d(r_bfo, bfo_sig, robust_nu)
    elif has_fuel:
        r_fuel = obs.fuel_km - fuel
        chi2 += (r_fuel / SIGMA_FUEL_KM) ** 2
        dof += 1
        if robust_nu is None:
            ll += _gauss_logpdf_1d(r_fuel, SIGMA_FUEL_KM)
        else:
            ll += _student_t_logpdf_1d(r_fuel, SIGMA_FUEL_KM, robust_nu)

    if "Hydro" in active:
        r_az = angle_diff_deg(obs.ha01_az_deg, az1)
        r_dt = obs.dt12_s - dt12
        chi2 += (r_az / SIGMA_HA01_AZ_DEG) ** 2 + (r_dt / SIGMA_DT12_S) ** 2
        dof += 2
        if robust_nu is None:
            ll += _gauss_logpdf_1d(r_az, SIGMA_HA01_AZ_DEG) + _gauss_logpdf_1d(r_dt, SIGMA_DT12_S)
        else:
            ll += _student_t_logpdf_2d(r_az, r_dt, SIGMA_HA01_AZ_DEG, SIGMA_DT12_S, 0.0, robust_nu)

    if "Drift" in active:
        r_t = obs.drift_time_days - d_time
        r_lat = obs.drift_lat_deg - d_lat
        chi2 += (r_t / SIGMA_DRIFT_TIME_DAYS) ** 2 + (r_lat / SIGMA_DRIFT_LAT_DEG) ** 2
        dof += 2
        if robust_nu is None:
            ll += _gauss_logpdf_1d(r_t, SIGMA_DRIFT_TIME_DAYS) + _gauss_logpdf_1d(r_lat, SIGMA_DRIFT_LAT_DEG)
        else:
            ll += _student_t_logpdf_2d(r_t, r_lat, SIGMA_DRIFT_TIME_DAYS, SIGMA_DRIFT_LAT_DEG, 0.0, robust_nu)

    if "Sonar" in active and obs.sonar_non_detected:
        p_surv = np.clip(1.0 - sonar_eta * p_det, 1e-6, 1.0)
        ll += np.log(p_surv)

    return ll, chi2, dof


def _draw_site_from_prior(
    rng: np.random.Generator,
    corridor: ArcCorridor,
    condition_non_detected: bool,
    eta_true: float,
    d_perp_prior_halfwidth_km: float = 120.0,
) -> tuple[float, float, float, float]:
    """Draw (lat, lon, s_km, d_perp_km) uniformly in (s, d_perp) on corridor (within ±1.9% of exact WGS84 surface area), optionally conditioned on non-detection."""
    while True:
        s = float(rng.uniform(0.0, corridor.arc_length_km))
        dp = float(rng.uniform(-d_perp_prior_halfwidth_km, d_perp_prior_halfwidth_km))
        lat_a, lon_a = corridor.s_dperp_to_latlon(s, dp)
        lat = float(lat_a)
        lon = float(lon_a)
        if not condition_non_detected:
            return lat, lon, s, dp
        p_det = float(sonar_p_det(np.array(lat), np.array(dp)))
        if rng.random() < (1.0 - eta_true * p_det):
            return lat, lon, s, dp


def _simulate_observation_at(
    rng: np.random.Generator,
    corridor: ArcCorridor,
    lat: float,
    lon: float,
    regime: str,
) -> Observation:
    """Simulate a single noisy observation vector at (lat, lon) under the specified regime."""
    lat_arr = np.array(lat)
    lon_arr = np.array(lon)

    bto_true = float(predict_bto_us(lat_arr, lon_arr, corridor))
    bfo_true, bfo_sig, _ = predict_bfo_and_sigma(lat_arr, lon_arr)
    bfo_true = float(bfo_true)
    bfo_sig = float(bfo_sig)
    fuel_true = float(predict_fuel_km(lat_arr, lon_arr))

    if regime == "misspecified":
        c_sofar = C_SOFAR_KM_S + float(rng.uniform(-0.015, 0.015))
        rho = 0.75
        # Heavy-tailed t_4 correlated draws scaled to unit variance
        t_scale = np.sqrt(4.0 / rng.chisquare(4.0))
        z1 = float(rng.normal()) * t_scale * np.sqrt(0.5)  # variance of t_4 is 2, normalize by sqrt(2)
        z2 = float(rng.normal()) * t_scale * np.sqrt(0.5)
        e_bfo = z1
        e_fuel = rho * z1 + np.sqrt(1.0 - rho * rho) * z2
        drift_bias_days = float(rng.uniform(-45.0, 45.0))
    else:
        c_sofar = C_SOFAR_KM_S
        rho = RHO_BFO_FUEL_NOMINAL
        z1 = float(rng.normal())
        z2 = float(rng.normal())
        e_bfo = z1
        e_fuel = rho * z1 + np.sqrt(1.0 - rho * rho) * z2
        drift_bias_days = 0.0

    az1_true, dt12_true = predict_hydro(lat_arr, lon_arr, c_sofar_km_s=c_sofar)
    d_time_true, d_lat_true = predict_drift(lat_arr, lon_arr)

    bto_obs = bto_true + float(rng.normal(0.0, SIGMA_BTO_EFF_US))
    bfo_obs = bfo_true + bfo_sig * e_bfo
    fuel_obs = fuel_true + SIGMA_FUEL_KM * e_fuel
    az1_obs = float((float(az1_true) + rng.normal(0.0, SIGMA_HA01_AZ_DEG)) % 360.0)
    dt12_obs = float(dt12_true) + float(rng.normal(0.0, SIGMA_DT12_S))
    d_time_obs = float(d_time_true) + drift_bias_days + float(rng.normal(0.0, SIGMA_DRIFT_TIME_DAYS))
    d_lat_obs = float(d_lat_true) + float(rng.normal(0.0, SIGMA_DRIFT_LAT_DEG))

    return Observation(
        bto_us=bto_obs,
        bfo_hz=bfo_obs,
        fuel_km=fuel_obs,
        ha01_az_deg=az1_obs,
        dt12_s=dt12_obs,
        drift_time_days=d_time_obs,
        drift_lat_deg=d_lat_obs,
        sonar_non_detected=True,
    )


def generate_trials(
    regime: str,
    n_trials: int,
    seed: int,
    corridor: ArcCorridor,
    condition_non_detected: bool = True,
    d_perp_prior_halfwidth_km: float = 120.0,
) -> list[PlantedTrial]:
    """Generate deterministic planted crash-site trials for one of the 4 FREEZE.md regimes.

    Regimes:
      - 'clean': Regime 1 (nominal correlated Gaussian, eta_true=0.95)
      - 'misspecified': Regime 2 (rho=0.75 t_4 wind, SOFAR bias, drift bias, eta_true=0.65)
      - 'corrupted': Regime 3 (single randomly chosen observable receives 6-14 sigma outlier)
      - 'scrambled_null': Regime 4 (each observable drawn from an independent random site)
    """
    rng = np.random.default_rng(seed)
    eta_true = 0.65 if regime == "misspecified" else SONAR_ETA_NOMINAL
    trials: list[PlantedTrial] = []

    for tid in range(n_trials):
        if regime == "scrambled_null":
            # Primary reference site (used for BTO)
            lat0, lon0, s0, dp0 = _draw_site_from_prior(
                rng, corridor, condition_non_detected=condition_non_detected, eta_true=eta_true,
                d_perp_prior_halfwidth_km=d_perp_prior_halfwidth_km,
            )
            obs_bto = _simulate_observation_at(rng, corridor, lat0, lon0, "clean")
            # Independent random sites for BFO, Fuel, Hydro, Drift
            sites = [
                _draw_site_from_prior(
                    rng, corridor, condition_non_detected=False, eta_true=eta_true,
                    d_perp_prior_halfwidth_km=d_perp_prior_halfwidth_km,
                )
                for _ in range(4)
            ]
            obs_bfo = _simulate_observation_at(rng, corridor, sites[0][0], sites[0][1], "clean")
            obs_fuel = _simulate_observation_at(rng, corridor, sites[1][0], sites[1][1], "clean")
            obs_hydro = _simulate_observation_at(rng, corridor, sites[2][0], sites[2][1], "clean")
            obs_drift = _simulate_observation_at(rng, corridor, sites[3][0], sites[3][1], "clean")
            obs = Observation(
                bto_us=obs_bto.bto_us,
                bfo_hz=obs_bfo.bfo_hz,
                fuel_km=obs_fuel.fuel_km,
                ha01_az_deg=obs_hydro.ha01_az_deg,
                dt12_s=obs_hydro.dt12_s,
                drift_time_days=obs_drift.drift_time_days,
                drift_lat_deg=obs_drift.drift_lat_deg,
                sonar_non_detected=True,
            )
            trials.append(
                PlantedTrial(
                    trial_id=tid,
                    regime=regime,
                    true_lat=lat0,
                    true_lon=lon0,
                    true_s_km=s0,
                    true_dperp_km=dp0,
                    obs=obs,
                    is_scrambled_null=True,
                )
            )
            continue

        lat, lon, s, dp = _draw_site_from_prior(
            rng, corridor, condition_non_detected=condition_non_detected, eta_true=eta_true,
            d_perp_prior_halfwidth_km=d_perp_prior_halfwidth_km,
        )
        base_regime = "misspecified" if regime == "misspecified" else "clean"
        obs = _simulate_observation_at(rng, corridor, lat, lon, base_regime)
        corrupted_name: str | None = None
        corrupt_sig = 0.0

        if regime == "corrupted":
            target = str(rng.choice(["BTO", "BFO", "Fuel", "Hydro", "Drift"]))
            corrupted_name = target
            sign = float(rng.choice([-1.0, 1.0]))
            mag = float(rng.uniform(6.0, 14.0))
            corrupt_sig = sign * mag
            if target == "BTO":
                obs = Observation(
                    bto_us=obs.bto_us + corrupt_sig * SIGMA_BTO_EFF_US,
                    bfo_hz=obs.bfo_hz,
                    fuel_km=obs.fuel_km,
                    ha01_az_deg=obs.ha01_az_deg,
                    dt12_s=obs.dt12_s,
                    drift_time_days=obs.drift_time_days,
                    drift_lat_deg=obs.drift_lat_deg,
                    sonar_non_detected=obs.sonar_non_detected,
                )
            elif target == "BFO":
                _, bfo_sig, _ = predict_bfo_and_sigma(np.array(lat), np.array(lon))
                obs = Observation(
                    bto_us=obs.bto_us,
                    bfo_hz=obs.bfo_hz + corrupt_sig * float(bfo_sig),
                    fuel_km=obs.fuel_km,
                    ha01_az_deg=obs.ha01_az_deg,
                    dt12_s=obs.dt12_s,
                    drift_time_days=obs.drift_time_days,
                    drift_lat_deg=obs.drift_lat_deg,
                    sonar_non_detected=obs.sonar_non_detected,
                )
            elif target == "Fuel":
                obs = Observation(
                    bto_us=obs.bto_us,
                    bfo_hz=obs.bfo_hz,
                    fuel_km=obs.fuel_km + corrupt_sig * SIGMA_FUEL_KM,
                    ha01_az_deg=obs.ha01_az_deg,
                    dt12_s=obs.dt12_s,
                    drift_time_days=obs.drift_time_days,
                    drift_lat_deg=obs.drift_lat_deg,
                    sonar_non_detected=obs.sonar_non_detected,
                )
            elif target == "Hydro":
                # Corrupt both bearing and differential time (e.g. wrong-event detection)
                obs = Observation(
                    bto_us=obs.bto_us,
                    bfo_hz=obs.bfo_hz,
                    fuel_km=obs.fuel_km,
                    ha01_az_deg=float((obs.ha01_az_deg + corrupt_sig * SIGMA_HA01_AZ_DEG) % 360.0),
                    dt12_s=obs.dt12_s + corrupt_sig * SIGMA_DT12_S,
                    drift_time_days=obs.drift_time_days,
                    drift_lat_deg=obs.drift_lat_deg,
                    sonar_non_detected=obs.sonar_non_detected,
                )
            elif target == "Drift":
                obs = Observation(
                    bto_us=obs.bto_us,
                    bfo_hz=obs.bfo_hz,
                    fuel_km=obs.fuel_km,
                    ha01_az_deg=obs.ha01_az_deg,
                    dt12_s=obs.dt12_s,
                    drift_time_days=obs.drift_time_days + corrupt_sig * SIGMA_DRIFT_TIME_DAYS,
                    drift_lat_deg=obs.drift_lat_deg + 0.5 * corrupt_sig * SIGMA_DRIFT_LAT_DEG,
                    sonar_non_detected=obs.sonar_non_detected,
                )

        trials.append(
            PlantedTrial(
                trial_id=tid,
                regime=regime,
                true_lat=lat,
                true_lon=lon,
                true_s_km=s,
                true_dperp_km=dp,
                obs=obs,
                corrupted_observable=corrupted_name,
                corruption_sigma=corrupt_sig,
                is_scrambled_null=False,
            )
        )

    return trials
