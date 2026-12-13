"""Public WGS84 geodesy and 7th-arc curvilinear coordinate system."""

from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

# Public WGS84 ellipsoid constants
WGS84_A_KM = 6378.137
WGS84_F = 1.0 / 298.257223563
WGS84_B_KM = WGS84_A_KM * (1.0 - WGS84_F)
WGS84_E2 = 2.0 * WGS84_F - WGS84_F * WGS84_F
SPEED_OF_LIGHT_KM_S = 299792.458

# Nominal Inmarsat 3F1 satellite state at 00:19 UTC (public geostationary reference)
SAT_LAT_DEG = 1.65
SAT_LON_DEG = 64.50
SAT_ALT_KM = 35786.0
SAT_VEL_ECEF_M_S = np.array([0.0, 0.0, 2.5], dtype=np.float64)

# Nominal 7th-arc anchor point in Southern Indian Ocean
ARC_ANCHOR_LAT_DEG = -34.5
ARC_ANCHOR_LON_DEG = 93.0


def llh_to_ecef(
    lat_deg: np.ndarray | float,
    lon_deg: np.ndarray | float,
    h_km: np.ndarray | float = 0.0,
) -> np.ndarray:
    """Convert WGS84 geodetic (lat_deg, lon_deg, h_km) to ECEF (km).

    Returns array of shape (..., 3).
    """
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    sin_lat = np.sin(lat)
    cos_lat = np.cos(lat)
    sin_lon = np.sin(lon)
    cos_lon = np.cos(lon)

    N = WGS84_A_KM / np.sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
    x = (N + h_km) * cos_lat * cos_lon
    y = (N + h_km) * cos_lat * sin_lon
    z = (N * (1.0 - WGS84_E2) + h_km) * sin_lat
    return np.stack([x, y, z], axis=-1)


def ecef_to_llh(ecef_km: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Convert ECEF (km) shape (..., 3) to WGS84 (lat_deg, lon_deg, h_km) via Bowring iteration."""
    x = ecef_km[..., 0]
    y = ecef_km[..., 1]
    z = ecef_km[..., 2]
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    # Initial estimate
    lat = np.arctan2(z, p * (1.0 - WGS84_E2))
    for _ in range(5):
        sin_lat = np.sin(lat)
        N = WGS84_A_KM / np.sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
        lat = np.arctan2(z + WGS84_E2 * N * sin_lat, p)
    sin_lat = np.sin(lat)
    cos_lat = np.cos(lat)
    N = WGS84_A_KM / np.sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
    h = np.where(np.abs(cos_lat) > 1e-10, p / np.maximum(np.abs(cos_lat), 1e-10) - N, np.abs(z) / np.maximum(np.abs(sin_lat), 1e-10) - N * (1.0 - WGS84_E2))
    return np.rad2deg(lat), np.rad2deg(lon), h


def sat_ecef_km() -> np.ndarray:
    """Return nominal satellite ECEF position vector (km), shape (3,)."""
    return llh_to_ecef(SAT_LAT_DEG, SAT_LON_DEG, SAT_ALT_KM)


def slant_range_km(lat_deg: np.ndarray | float, lon_deg: np.ndarray | float) -> np.ndarray:
    """Exact WGS84 geometric slant range (km) from surface point(s) to satellite."""
    pos = llh_to_ecef(lat_deg, lon_deg, 0.0)
    sat = sat_ecef_km()
    diff = sat - pos
    return np.linalg.norm(diff, axis=-1)


def los_unit_vector_ecef(lat_deg: np.ndarray | float, lon_deg: np.ndarray | float) -> np.ndarray:
    """Unit line-of-sight vector in ECEF from surface point(s) toward satellite."""
    pos = llh_to_ecef(lat_deg, lon_deg, 0.0)
    sat = sat_ecef_km()
    diff = sat - pos
    dist = np.linalg.norm(diff, axis=-1, keepdims=True)
    return diff / dist


def enu_basis_ecef(lat_deg: np.ndarray | float, lon_deg: np.ndarray | float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Local East, North, Up unit vectors in ECEF at (lat_deg, lon_deg)."""
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    sin_lat, cos_lat = np.sin(lat), np.cos(lat)
    sin_lon, cos_lon = np.sin(lon), np.cos(lon)

    east = np.stack([-sin_lon, cos_lon, np.zeros_like(sin_lon)], axis=-1)
    north = np.stack([-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat], axis=-1)
    up = np.stack([cos_lat * cos_lon, cos_lat * sin_lon, sin_lat], axis=-1)
    return east, north, up


def vincenty_distance_km(
    lat1_deg: np.ndarray | float,
    lon1_deg: np.ndarray | float,
    lat2_deg: np.ndarray | float,
    lon2_deg: np.ndarray | float,
) -> np.ndarray:
    """Vectorized WGS84 Vincenty inverse geodesic distance (km).

    Accurate to < 0.001 km across non-antipodal Indian Ocean baselines.
    """
    lat1, lon1, lat2, lon2 = np.broadcast_arrays(
        np.asarray(lat1_deg, dtype=np.float64),
        np.asarray(lon1_deg, dtype=np.float64),
        np.asarray(lat2_deg, dtype=np.float64),
        np.asarray(lon2_deg, dtype=np.float64),
    )
    phi1 = np.deg2rad(lat1)
    phi2 = np.deg2rad(lat2)
    L = np.deg2rad(lon2 - lon1)

    U1 = np.arctan((1.0 - WGS84_F) * np.tan(phi1))
    U2 = np.arctan((1.0 - WGS84_F) * np.tan(phi2))
    sinU1, cosU1 = np.sin(U1), np.cos(U1)
    sinU2, cosU2 = np.sin(U2), np.cos(U2)

    lam = L.copy()
    sin_sigma = np.zeros_like(lam)
    cos_sigma = np.ones_like(lam)
    sigma = np.zeros_like(lam)
    cos2_alpha = np.ones_like(lam)
    cos_2sigma_m = np.zeros_like(lam)

    coincident = (np.abs(phi1 - phi2) < 1e-13) & (np.abs(L) < 1e-13)

    for _ in range(15):
        sin_lam = np.sin(lam)
        cos_lam = np.cos(lam)
        t1 = cosU2 * sin_lam
        t2 = cosU1 * sinU2 - sinU1 * cosU2 * cos_lam
        sin_sigma = np.hypot(t1, t2)
        cos_sigma = sinU1 * sinU2 + cosU1 * cosU2 * cos_lam
        sigma = np.arctan2(sin_sigma, cos_sigma)

        safe_sin_sigma = np.where(sin_sigma > 1e-15, sin_sigma, 1.0)
        sin_alpha = np.where(sin_sigma > 1e-15, cosU1 * cosU2 * sin_lam / safe_sin_sigma, 0.0)
        cos2_alpha = np.maximum(1.0 - sin_alpha * sin_alpha, 0.0)
        cos_2sigma_m = np.where(
            cos2_alpha > 1e-15,
            cos_sigma - 2.0 * sinU1 * sinU2 / np.where(cos2_alpha > 1e-15, cos2_alpha, 1.0),
            0.0,
        )
        C = (WGS84_F / 16.0) * cos2_alpha * (4.0 + WGS84_F * (4.0 - 3.0 * cos2_alpha))
        lam_next = L + (1.0 - C) * WGS84_F * sin_alpha * (
            sigma + C * sin_sigma * (cos_2sigma_m + C * cos_sigma * (-1.0 + 2.0 * cos_2sigma_m * cos_2sigma_m))
        )
        if np.max(np.abs(lam_next - lam)) < 1e-12:
            lam = lam_next
            break
        lam = lam_next

    u2 = cos2_alpha * (WGS84_A_KM * WGS84_A_KM - WGS84_B_KM * WGS84_B_KM) / (WGS84_B_KM * WGS84_B_KM)
    A = 1.0 + (u2 / 16384.0) * (4096.0 + u2 * (-768.0 + u2 * (320.0 - 175.0 * u2)))
    B = (u2 / 1024.0) * (256.0 + u2 * (-128.0 + u2 * (74.0 - 47.0 * u2)))
    delta_sigma = B * sin_sigma * (
        cos_2sigma_m
        + (B / 4.0)
        * (
            cos_sigma * (-1.0 + 2.0 * cos_2sigma_m * cos_2sigma_m)
            - (B / 6.0)
            * cos_2sigma_m
            * (-3.0 + 4.0 * sin_sigma * sin_sigma)
            * (-3.0 + 4.0 * cos_2sigma_m * cos_2sigma_m)
        )
    )
    dist = WGS84_B_KM * A * (sigma - delta_sigma)
    dist = np.where(coincident, 0.0, dist)
    return dist


def initial_bearing_deg(
    lat1_deg: np.ndarray | float,
    lon1_deg: np.ndarray | float,
    lat2_deg: np.ndarray | float,
    lon2_deg: np.ndarray | float,
) -> np.ndarray:
    """Initial geodesic azimuth (degrees clockwise from North, [0, 360)) from point 1 to point 2."""
    phi1 = np.deg2rad(lat1_deg)
    phi2 = np.deg2rad(lat2_deg)
    dlon = np.deg2rad(lon2_deg - lon1_deg)
    # Reduced latitudes for ellipsoidal azimuth accuracy
    U1 = np.arctan((1.0 - WGS84_F) * np.tan(phi1))
    U2 = np.arctan((1.0 - WGS84_F) * np.tan(phi2))
    y = np.sin(dlon) * np.cos(U2)
    x = np.cos(U1) * np.sin(U2) - np.sin(U1) * np.cos(U2) * np.cos(dlon)
    return np.mod(np.rad2deg(np.arctan2(y, x)), 360.0)


def angle_diff_deg(a_deg: np.ndarray | float, b_deg: np.ndarray | float) -> np.ndarray:
    """Signed minimal angular difference (a - b) wrapped into [-180, 180)."""
    return (np.asarray(a_deg) - np.asarray(b_deg) + 180.0) % 360.0 - 180.0


@dataclass(frozen=True)
class ArcCorridor:
    """Curvilinear WGS84 coordinate system aligned with the nominal 7th arc (25°S–40°S)."""

    lat_min: float = -40.0
    lat_max: float = -25.0
    d_perp_max_km: float = 120.0
    r7_km: float = 0.0
    arc_length_km: float = 0.0
    _lat_spline: CubicSpline | None = None
    _lon_spline: CubicSpline | None = None
    _s_from_lat: CubicSpline | None = None

    @classmethod
    def build(cls, lat_min: float = -40.0, lat_max: float = -25.0, d_perp_max_km: float = 120.0) -> "ArcCorridor":
        r7 = float(slant_range_km(ARC_ANCHOR_LAT_DEG, ARC_ANCHOR_LON_DEG))
        lats = np.linspace(lat_min, lat_max, 301)
        lons = np.empty_like(lats)
        for i, lat in enumerate(lats):
            # Solve slant_range_km(lat, lon) == r7 for eastern arc (lon in [70, 120])
            lons[i] = brentq(lambda lo: float(slant_range_km(lat, lo)) - r7, 66.0, 125.0, xtol=1e-11)

        seg_dists = vincenty_distance_km(lats[:-1], lons[:-1], lats[1:], lons[1:])
        s_vals = np.concatenate([[0.0], np.cumsum(seg_dists)])
        total_len = float(s_vals[-1])

        return cls(
            lat_min=lat_min,
            lat_max=lat_max,
            d_perp_max_km=d_perp_max_km,
            r7_km=r7,
            arc_length_km=total_len,
            _lat_spline=CubicSpline(s_vals, lats),
            _lon_spline=CubicSpline(s_vals, lons),
            _s_from_lat=CubicSpline(lats, s_vals),
        )

    def arc_point(self, s_km: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
        """Return (lat_deg, lon_deg) on the nominal 7th arc at along-arc coordinate s_km."""
        s = np.clip(np.asarray(s_km, dtype=np.float64), 0.0, self.arc_length_km)
        return self._lat_spline(s), self._lon_spline(s)

    def s_dperp_to_latlon(
        self, s_km: np.ndarray | float, d_perp_km: np.ndarray | float
    ) -> tuple[np.ndarray, np.ndarray]:
        """Map (s_km, d_perp_km) to WGS84 (lat_deg, lon_deg).

        Positive d_perp_km moves outward away from the satellite (increasing slant range)
        perpendicular to the 7th arc in the local WGS84 tangent plane, then projects onto h=0.
        """
        s, dp = np.broadcast_arrays(np.asarray(s_km, dtype=np.float64), np.asarray(d_perp_km, dtype=np.float64))
        lat0, lon0 = self.arc_point(s)
        pos0 = llh_to_ecef(lat0, lon0, 0.0)

        # Tangent vector along arc via finite difference
        eps = 0.05
        s_plus = np.minimum(s + eps, self.arc_length_km)
        s_minus = np.maximum(s - eps, 0.0)
        lat_p, lon_p = self.arc_point(s_plus)
        lat_m, lon_m = self.arc_point(s_minus)
        tang = llh_to_ecef(lat_p, lon_p, 0.0) - llh_to_ecef(lat_m, lon_m, 0.0)
        tang = tang / np.linalg.norm(tang, axis=-1, keepdims=True)

        # Local Up unit vector
        _, _, up = enu_basis_ecef(lat0, lon0)
        # Cross-arc horizontal unit vector = cross(tang, up) oriented away from satellite
        perp = np.cross(tang, up)
        perp = perp / np.linalg.norm(perp, axis=-1, keepdims=True)
        # Check orientation: dot with (pos0 - sat) should be positive (increasing slant range)
        sat = sat_ecef_km()
        away = pos0 - sat
        sign = np.where(np.sum(perp * away, axis=-1, keepdims=True) >= 0.0, 1.0, -1.0)
        perp = perp * sign

        # Move along local geodesic arc using great-circle/chord step on local radius of curvature
        # For |d_perp| <= 120 km (~1.1 deg), spherical-chord adjustment gives < 0.01 km error
        r_local = np.linalg.norm(pos0, axis=-1, keepdims=True)
        theta = dp[..., None] / r_local
        pos_new = pos0 + r_local * (np.sin(theta) * perp - (1.0 - np.cos(theta)) * up)
        lat_new, lon_new, _ = ecef_to_llh(pos_new)
        return lat_new, lon_new

    def latlon_to_s_dperp(
        self, lat_deg: np.ndarray | float, lon_deg: np.ndarray | float
    ) -> tuple[np.ndarray, np.ndarray]:
        """Inverse map WGS84 (lat_deg, lon_deg) -> (s_km, d_perp_km) via 2-step Newton projection."""
        lat, lon = np.broadcast_arrays(np.asarray(lat_deg, dtype=np.float64), np.asarray(lon_deg, dtype=np.float64))
        pos = llh_to_ecef(lat, lon, 0.0)
        s = np.clip(self._s_from_lat(np.clip(lat, self.lat_min, self.lat_max)), 0.0, self.arc_length_km)

        for _ in range(4):
            lat0, lon0 = self.arc_point(s)
            pos0 = llh_to_ecef(lat0, lon0, 0.0)
            eps = 0.05
            s_p = np.minimum(s + eps, self.arc_length_km)
            s_m = np.maximum(s - eps, 0.0)
            t_vec = llh_to_ecef(*self.arc_point(s_p), 0.0) - llh_to_ecef(*self.arc_point(s_m), 0.0)
            t_unit = t_vec / np.linalg.norm(t_vec, axis=-1, keepdims=True)
            ds = np.sum((pos - pos0) * t_unit, axis=-1)
            s = np.clip(s + ds, 0.0, self.arc_length_km)

        lat0, lon0 = self.arc_point(s)
        pos0 = llh_to_ecef(lat0, lon0, 0.0)
        dist = vincenty_distance_km(lat0, lon0, lat, lon)
        # Sign: positive if slant range > r7
        r_pt = slant_range_km(lat, lon)
        sign = np.where(r_pt >= self.r7_km, 1.0, -1.0)
        return s, sign * dist

    def surface_jacobian_km2_per_grid(
        self, s_km: np.ndarray, d_perp_km: np.ndarray
    ) -> np.ndarray:
        """Exact area Jacobian |det(d(x)/d(s, d_perp))| (dimensionless, ~1.0) on WGS84 surface."""
        eps = 0.25
        s_p = np.minimum(s_km + eps, self.arc_length_km)
        s_m = np.maximum(s_km - eps, 0.0)
        ds_actual = s_p - s_m
        p_sp = llh_to_ecef(*self.s_dperp_to_latlon(s_p, d_perp_km), 0.0)
        p_sm = llh_to_ecef(*self.s_dperp_to_latlon(s_m, d_perp_km), 0.0)
        dp_ds = (p_sp - p_sm) / ds_actual[..., None]

        p_dp = llh_to_ecef(*self.s_dperp_to_latlon(s_km, d_perp_km + eps), 0.0)
        p_dm = llh_to_ecef(*self.s_dperp_to_latlon(s_km, d_perp_km - eps), 0.0)
        dp_dd = (p_dp - p_dm) / (2.0 * eps)

        cross = np.cross(dp_ds, dp_dd)
        return np.linalg.norm(cross, axis=-1)
