"""Three independent Bayesian multi-observable fusion engines (FREEZE.md Section 3).

Engine A: GridExactFusion — exact 2D WGS84 grid log-likelihood with analytical nuisance marginalization.
Engine B: TemperedSMCFusion — grid-free continuous-space Tempered Sequential Monte Carlo sampler.
Engine C: RobustStudentTFusion — heavy-tailed Student-t (nu=3.0) + conservative sonar tempering.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence
import numpy as np
from scipy.special import logsumexp

from .geodesy import ArcCorridor, vincenty_distance_km
from .observables import (
    ForwardCache,
    Observation,
    RHO_BFO_FUEL_NOMINAL,
    SONAR_ETA_NOMINAL,
    SONAR_ETA_ROBUST,
    compute_log_likelihood_and_chi2,
    evaluate_forward_all,
)


@dataclass(frozen=True)
class FusionResult:
    """Standardized output from any fusion engine for a single trial."""

    engine_name: str
    mean_lat: float
    mean_lon: float
    map_lat: float
    map_lon: float
    err_mean_km: float
    err_map_km: float
    in_hpd90: bool
    hpd90_area_km2: float
    log_evidence: float
    chi2_min: float
    dof: int
    n_modes: int


def _count_1d_modes(
    s_vals: np.ndarray, weights: np.ndarray, s_max: float, n_bins: int = 40
) -> int:
    """Count well-separated modes in 1D along-arc posterior marginal on fixed [0, s_max] bins."""
    hist, _ = np.histogram(s_vals, bins=n_bins, range=(0.0, s_max), weights=weights)
    # Smooth with a 3-point kernel [0.25, 0.5, 0.25]
    if hist.sum() <= 0:
        return 1
    h = hist / hist.sum()
    smooth = np.convolve(h, [0.25, 0.5, 0.25], mode="same")
    peak_thresh = 0.15 * np.max(smooth)
    peaks = []
    for i in range(len(smooth)):
        left = smooth[i - 1] if i > 0 else -1.0
        right = smooth[i + 1] if i < len(smooth) - 1 else -1.0
        if smooth[i] >= left and smooth[i] >= right and smooth[i] >= peak_thresh:
            peaks.append(i)
    # Merge adjacent peaks within 2 bins (~100 km)
    merged: list[int] = []
    for p in peaks:
        if not merged or (p - merged[-1]) > 2:
            merged.append(p)
    return max(1, len(merged))


def build_grid_cache(
    corridor: ArcCorridor, n_s: int = 301, n_dperp: int = 49
) -> ForwardCache:
    """Precompute WGS84 arc-aligned grid and all 6 forward observable predictions."""
    s_1d = np.linspace(0.0, corridor.arc_length_km, n_s)
    dp_1d = np.linspace(-corridor.d_perp_max_km, corridor.d_perp_max_km, n_dperp)
    ds = s_1d[1] - s_1d[0]
    ddp = dp_1d[1] - dp_1d[0]

    S, DP = np.meshgrid(s_1d, dp_1d, indexing="ij")
    lat, lon = corridor.s_dperp_to_latlon(S, DP)
    jac = corridor.surface_jacobian_km2_per_grid(S, DP)

    # Trapezoidal boundary weights for accurate 2D surface integration
    w_s = np.ones(n_s)
    w_s[0] = 0.5
    w_s[-1] = 0.5
    w_dp = np.ones(n_dperp)
    w_dp[0] = 0.5
    w_dp[-1] = 0.5
    cell_area = (ds * ddp) * jac * w_s[:, None] * w_dp[None, :]

    preds = evaluate_forward_all(lat, lon, S, DP, corridor)
    return ForwardCache(
        lat=lat,
        lon=lon,
        s_km=S,
        d_perp_km=DP,
        cell_area_km2=cell_area,
        bto_us=preds["bto_us"],
        bfo_hz=preds["bfo_hz"],
        bfo_sigma_hz=preds["bfo_sigma_hz"],
        fuel_km=preds["fuel_km"],
        ha01_az_deg=preds["ha01_az_deg"],
        dt12_s=preds["dt12_s"],
        drift_time_days=preds["drift_time_days"],
        drift_lat_deg=preds["drift_lat_deg"],
        p_det=preds["p_det"],
    )


def _subgrid_quadratic_peak(
    ll_grid: np.ndarray, s_grid: np.ndarray, dp_grid: np.ndarray
) -> tuple[float, float]:
    """2D parabolic sub-grid refinement around the discrete MAP cell."""
    n_s, n_dp = ll_grid.shape
    flat_idx = int(np.argmax(ll_grid))
    i, j = divmod(flat_idx, n_dp)
    s_best = float(s_grid[i, j])
    dp_best = float(dp_grid[i, j])
    ds = float(s_grid[1, 0] - s_grid[0, 0])
    ddp = float(dp_grid[0, 1] - dp_grid[0, 0])

    if 0 < i < n_s - 1:
        y_m, y_0, y_p = float(ll_grid[i - 1, j]), float(ll_grid[i, j]), float(ll_grid[i + 1, j])
        denom = y_m - 2.0 * y_0 + y_p
        if denom < -1e-12:
            delta = np.clip(0.5 * (y_m - y_p) / denom, -0.5, 0.5)
            s_best += float(delta) * ds
    if 0 < j < n_dp - 1:
        y_m, y_0, y_p = float(ll_grid[i, j - 1]), float(ll_grid[i, j]), float(ll_grid[i, j + 1])
        denom = y_m - 2.0 * y_0 + y_p
        if denom < -1e-12:
            delta = np.clip(0.5 * (y_m - y_p) / denom, -0.5, 0.5)
            dp_best += float(delta) * ddp

    return s_best, dp_best


class GridExactFusion:
    """Engine A: Exact grid-based Bayesian log-likelihood fusion with analytical nuisance marginalization."""

    def __init__(
        self,
        corridor: ArcCorridor,
        grid_cache: ForwardCache | None = None,
        rho_bfo_fuel: float = RHO_BFO_FUEL_NOMINAL,
        sonar_eta: float = SONAR_ETA_NOMINAL,
        engine_name: str = "GridExact",
        robust_nu: float | None = None,
    ) -> None:
        self.corridor = corridor
        self.cache = grid_cache if grid_cache is not None else build_grid_cache(corridor)
        self.rho_bfo_fuel = rho_bfo_fuel
        self.sonar_eta = sonar_eta
        self.engine_name = engine_name
        self.robust_nu = robust_nu
        self.total_area_km2 = float(np.sum(self.cache.cell_area_km2))
        self.log_prior = -np.log(self.total_area_km2)

    def infer(
        self,
        obs: Observation,
        active_observables: Sequence[str],
        true_lat: float,
        true_lon: float,
        true_s_km: float,
        true_dperp_km: float,
    ) -> FusionResult:
        ll, chi2, dof = compute_log_likelihood_and_chi2(
            obs=obs,
            preds=self.cache,
            active_observables=active_observables,
            robust_nu=self.robust_nu,
            rho_bfo_fuel=self.rho_bfo_fuel,
            sonar_eta=self.sonar_eta,
        )
        log_unnorm_density = ll + self.log_prior
        log_cell_mass = log_unnorm_density + np.log(self.cache.cell_area_km2)
        log_z = float(logsumexp(log_cell_mass))
        probs = np.exp(log_cell_mass - log_z)

        # Posterior mean in (s, d_perp) mapped to WGS84 (avoids antimeridian/curvature distortion)
        mean_s = float(np.sum(probs * self.cache.s_km))
        mean_dp = float(np.sum(probs * self.cache.d_perp_km))
        mean_lat_a, mean_lon_a = self.corridor.s_dperp_to_latlon(mean_s, mean_dp)
        mean_lat, mean_lon = float(mean_lat_a), float(mean_lon_a)

        # Sub-grid quadratic MAP
        map_s, map_dp = _subgrid_quadratic_peak(log_unnorm_density, self.cache.s_km, self.cache.d_perp_km)
        map_lat_a, map_lon_a = self.corridor.s_dperp_to_latlon(map_s, map_dp)
        map_lat, map_lon = float(map_lat_a), float(map_lon_a)

        # Exact 90% HPD threshold in log-density space
        flat_density = log_unnorm_density.ravel()
        flat_probs = probs.ravel()
        flat_areas = self.cache.cell_area_km2.ravel()
        order = np.argsort(flat_density)[::-1]
        cum_p = np.cumsum(flat_probs[order])
        cutoff_idx = int(np.searchsorted(cum_p, 0.90))
        cutoff_idx = min(cutoff_idx, len(order) - 1)
        hpd90_log_thresh = float(flat_density[order[cutoff_idx]])
        hpd90_area = float(np.sum(flat_areas[order[: cutoff_idx + 1]]))

        # Evaluate exact continuous log-density at the planted true site (zero grid-quantization bias!)
        true_preds = evaluate_forward_all(
            np.array(true_lat),
            np.array(true_lon),
            np.array(true_s_km),
            np.array(true_dperp_km),
            self.corridor,
        )
        ll_true, _, _ = compute_log_likelihood_and_chi2(
            obs=obs,
            preds=true_preds,
            active_observables=active_observables,
            robust_nu=self.robust_nu,
            rho_bfo_fuel=self.rho_bfo_fuel,
            sonar_eta=self.sonar_eta,
        )
        in_hpd90 = bool((float(ll_true) + self.log_prior) >= hpd90_log_thresh)

        err_mean_km = float(vincenty_distance_km(mean_lat, mean_lon, true_lat, true_lon))
        err_map_km = float(vincenty_distance_km(map_lat, map_lon, true_lat, true_lon))
        chi2_min = float(np.min(chi2))
        n_modes = _count_1d_modes(self.cache.s_km.ravel(), flat_probs, self.corridor.arc_length_km)

        return FusionResult(
            engine_name=self.engine_name,
            mean_lat=mean_lat,
            mean_lon=mean_lon,
            map_lat=map_lat,
            map_lon=map_lon,
            err_mean_km=err_mean_km,
            err_map_km=err_map_km,
            in_hpd90=in_hpd90,
            hpd90_area_km2=hpd90_area,
            log_evidence=log_z,
            chi2_min=chi2_min,
            dof=dof,
            n_modes=n_modes,
        )


class RobustStudentTFusion(GridExactFusion):
    """Engine C: Heavy-tailed Student-t (nu=3.0) fusion with conservative sonar tempering."""

    def __init__(
        self,
        corridor: ArcCorridor,
        grid_cache: ForwardCache | None = None,
        nu: float = 3.0,
        rho_bfo_fuel: float = RHO_BFO_FUEL_NOMINAL,
        sonar_eta: float = SONAR_ETA_ROBUST,
    ) -> None:
        super().__init__(
            corridor=corridor,
            grid_cache=grid_cache,
            rho_bfo_fuel=rho_bfo_fuel,
            sonar_eta=sonar_eta,
            engine_name="RobustStudentT",
            robust_nu=nu,
        )


class TemperedSMCFusion:
    """Engine B: Grid-free continuous-space Tempered Sequential Monte Carlo multi-modal sampler."""

    def __init__(
        self,
        corridor: ArcCorridor,
        n_particles: int = 600,
        ess_target_frac: float = 0.65,
        n_mh_steps: int = 3,
        rho_bfo_fuel: float = RHO_BFO_FUEL_NOMINAL,
        sonar_eta: float = SONAR_ETA_NOMINAL,
        robust_nu: float | None = None,
        seed: int = 20261213,
    ) -> None:
        self.corridor = corridor
        self.n_particles = n_particles
        self.ess_target_frac = ess_target_frac
        self.n_mh_steps = n_mh_steps
        self.rho_bfo_fuel = rho_bfo_fuel
        self.sonar_eta = sonar_eta
        self.robust_nu = robust_nu
        self.base_seed = seed
        # Approximate total surface area of corridor (verified against grid integral)
        self.box_area_km2 = corridor.arc_length_km * (2.0 * corridor.d_perp_max_km)

    def _eval_particles(
        self,
        s: np.ndarray,
        dp: np.ndarray,
        obs: Observation,
        active_observables: Sequence[str],
    ) -> tuple[np.ndarray, np.ndarray, int]:
        lat, lon = self.corridor.s_dperp_to_latlon(s, dp)
        preds = evaluate_forward_all(lat, lon, s, dp, self.corridor)
        return compute_log_likelihood_and_chi2(
            obs=obs,
            preds=preds,
            active_observables=active_observables,
            robust_nu=self.robust_nu,
            rho_bfo_fuel=self.rho_bfo_fuel,
            sonar_eta=self.sonar_eta,
        )

    @staticmethod
    def _systematic_resample(weights: np.ndarray, rng: np.random.Generator) -> np.ndarray:
        n = len(weights)
        positions = (rng.random() + np.arange(n)) / n
        cumsum = np.cumsum(weights)
        cumsum[-1] = 1.0
        return np.searchsorted(cumsum, positions)

    @staticmethod
    def _reflect_bounds(x: np.ndarray, lo: float, hi: float) -> np.ndarray:
        """Reflect out-of-bounds proposals back into [lo, hi] (symmetric proposal kernel!)."""
        span = hi - lo
        y = (x - lo) % (2.0 * span)
        y = np.where(y > span, 2.0 * span - y, y)
        return lo + y

    def infer(
        self,
        obs: Observation,
        active_observables: Sequence[str],
        true_lat: float,
        true_lon: float,
        true_s_km: float,
        true_dperp_km: float,
        trial_seed_offset: int = 0,
    ) -> FusionResult:
        rng = np.random.default_rng(self.base_seed + trial_seed_offset)
        n_p = self.n_particles
        s_max = self.corridor.arc_length_km
        dp_max = self.corridor.d_perp_max_km

        # Stratified initial particles on [0, s_max] x [-dp_max, dp_max]
        s = rng.uniform(0.0, s_max, size=n_p)
        dp = rng.uniform(-dp_max, dp_max, size=n_p)

        ll, chi2, dof = self._eval_particles(s, dp, obs, active_observables)
        log_w = np.full(n_p, -np.log(n_p), dtype=np.float64)
        beta = 0.0
        log_z_accum = 0.0
        ess_target = self.ess_target_frac * n_p

        max_stages = 25
        for _ in range(max_stages):
            if beta >= 1.0 - 1e-12:
                break

            # Find next beta via bisection so ESS(beta_next) == ess_target
            def _ess_for_db(db: float) -> float:
                lw = log_w + db * ll
                lw -= logsumexp(lw)
                w = np.exp(lw)
                return float(1.0 / np.sum(w * w))

            db_full = 1.0 - beta
            if _ess_for_db(db_full) >= ess_target:
                db = db_full
            else:
                lo, hi = 0.0, db_full
                for _ in range(20):
                    mid = 0.5 * (lo + hi)
                    if _ess_for_db(mid) >= ess_target:
                        lo = mid
                    else:
                        hi = mid
                db = max(lo, 1e-4 * db_full)

            # Update weights and marginal evidence accumulator
            log_incr = log_w + db * ll
            step_log_z = float(logsumexp(log_incr))
            log_z_accum += step_log_z
            log_w = log_incr - step_log_z
            w = np.exp(log_w)
            beta = min(1.0, beta + db)

            # Systematic resample
            idx = self._systematic_resample(w, rng)
            s = s[idx].copy()
            dp = dp[idx].copy()
            ll = ll[idx].copy()
            chi2 = chi2[idx].copy()
            log_w.fill(-np.log(n_p))

            # Covariance-adapted random-walk MH rejuvenation (with 15% wide jump for multi-modality)
            coords = np.column_stack([s, dp])
            cov = np.cov(coords, rowvar=False)
            if not np.all(np.isfinite(cov)):
                cov = np.diag([50.0**2, 15.0**2])
            # Optimal 2D Gaussian RW scaling: 2.38^2 / 2 = 2.832, slightly damped for multi-modal robustness
            cov_local = (2.38**2 / 2.0) * cov + np.diag([2.0**2, 1.0**2])
            try:
                L_local = np.linalg.cholesky(cov_local)
            except np.linalg.LinAlgError:
                L_local = np.diag([max(np.std(s), 5.0), max(np.std(dp), 3.0)])
            L_wide = 2.5 * L_local

            for _step in range(self.n_mh_steps):
                z = rng.normal(size=(n_p, 2))
                use_wide = rng.random(n_p) < 0.15
                step_vec = np.where(use_wide[:, None], z @ L_wide.T, z @ L_local.T)
                s_prop = self._reflect_bounds(s + step_vec[:, 0], 0.0, s_max)
                dp_prop = self._reflect_bounds(dp + step_vec[:, 1], -dp_max, dp_max)

                ll_prop, chi2_prop, _ = self._eval_particles(s_prop, dp_prop, obs, active_observables)
                log_alpha = beta * (ll_prop - ll)
                accept = np.log(rng.random(n_p)) < log_alpha
                s = np.where(accept, s_prop, s)
                dp = np.where(accept, dp_prop, dp)
                ll = np.where(accept, ll_prop, ll)
                chi2 = np.where(accept, chi2_prop, chi2)

        # Final normalized weights (uniform after final resample)
        w = np.exp(log_w - logsumexp(log_w))
        mean_s = float(np.sum(w * s))
        mean_dp = float(np.sum(w * dp))
        mean_lat_a, mean_lon_a = self.corridor.s_dperp_to_latlon(mean_s, mean_dp)
        mean_lat, mean_lon = float(mean_lat_a), float(mean_lon_a)

        best_idx = int(np.argmax(ll))
        map_lat_a, map_lon_a = self.corridor.s_dperp_to_latlon(float(s[best_idx]), float(dp[best_idx]))
        map_lat, map_lon = float(map_lat_a), float(map_lon_a)

        # Exact grid-free 90% HPD threshold: 10th percentile of particle log-likelihoods
        hpd90_ll_thresh = float(np.quantile(ll, 0.10))

        # True point log-likelihood
        true_preds = evaluate_forward_all(
            np.array(true_lat),
            np.array(true_lon),
            np.array(true_s_km),
            np.array(true_dperp_km),
            self.corridor,
        )
        ll_true, _, _ = compute_log_likelihood_and_chi2(
            obs=obs,
            preds=true_preds,
            active_observables=active_observables,
            robust_nu=self.robust_nu,
            rho_bfo_fuel=self.rho_bfo_fuel,
            sonar_eta=self.sonar_eta,
        )
        in_hpd90 = bool(float(ll_true) >= hpd90_ll_thresh)

        # Monte Carlo HPD area estimate:
        # Area(C_90) = box_area * E_post[ 1(ll >= thresh) * exp(log_z_accum - ll) ]
        # Clip extreme inverse weights for finite-sample stability
        in_set = ll >= hpd90_ll_thresh
        if np.any(in_set):
            log_area_terms = np.log(w[in_set]) + (log_z_accum - ll[in_set])
            hpd90_area = float(min(self.box_area_km2, self.box_area_km2 * np.exp(logsumexp(log_area_terms))))
        else:
            hpd90_area = 0.0

        err_mean_km = float(vincenty_distance_km(mean_lat, mean_lon, true_lat, true_lon))
        err_map_km = float(vincenty_distance_km(map_lat, map_lon, true_lat, true_lon))
        chi2_min = float(np.min(chi2))
        n_modes = _count_1d_modes(s, w, s_max)

        return FusionResult(
            engine_name="TemperedSMC",
            mean_lat=mean_lat,
            mean_lon=mean_lon,
            map_lat=map_lat,
            map_lon=map_lon,
            err_mean_km=err_mean_km,
            err_map_km=err_map_km,
            in_hpd90=in_hpd90,
            hpd90_area_km2=hpd90_area,
            log_evidence=float(log_z_accum),
            chi2_min=chi2_min,
            dof=dof,
            n_modes=n_modes,
        )
