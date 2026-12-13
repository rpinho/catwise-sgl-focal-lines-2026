"""Mid-IR blackbody physics, WISE photometry, and SGL focal-line kinematics."""

from __future__ import annotations

import math
from typing import Tuple
import numpy as np

# Fundamental SI constants (CODATA 2018 / IAU 2012)
H_PLANCK = 6.62607015e-34      # J s
C_LIGHT = 2.99792458e8         # m / s
K_BOLTZ = 1.380649e-23         # J / K
SIGMA_SB = 5.670374419e-8      # W m^-2 K^-4
AU_M = 1.495978707e11          # m
JY_TO_SI = 1.0e-26             # W m^-2 Hz^-1 per Jy
ARCSEC_PER_RAD = 206264.80624709636

# WISE Vega zero-point flux densities (Jarrett et al. 2011, ApJ 735, 112)
W1_LAMBDA_M = 3.3526e-6
W2_LAMBDA_M = 4.6028e-6
W1_F0_JY = 309.540
W2_F0_JY = 171.787

# SGL focal-line nominal distance range
SGL_D_MIN_AU = 550.0
SGL_D_MAX_AU = 1000.0
SSB_MAX_OFFSET_AU = 0.010  # Jupiter + Saturn maximum solar reflex ~0.010 AU


def planck_b_nu(wavelength_m: float, temp_k: float) -> float:
    """Planck spectral radiance B_nu(lambda, T) in W m^-2 Hz^-1 sr^-1."""
    if temp_k <= 0.0:
        return 0.0
    nu = C_LIGHT / wavelength_m
    x = (H_PLANCK * nu) / (K_BOLTZ * temp_k)
    if x > 700.0:
        return 0.0
    return (2.0 * H_PLANCK * nu**3 / C_LIGHT**2) / math.expm1(x)


def blackbody_wise_mags(
    temp_k: float,
    radius_m: float,
    dist_au: float,
    emissivity: float = 1.0,
) -> Tuple[float, float, float]:
    """Compute (W1_mag, W2_mag, L_th_watts) for an isothermal spherical radiator.

    For a sphere of effective radius R_eff and emissivity eps:
      - Bolometric thermal luminosity: L_th = 4 * pi * R_eff^2 * eps * sigma_SB * T^4
      - Observed flux density: F_nu(lambda) = eps * pi * (R_eff / d)^2 * B_nu(lambda, T)
    """
    d_m = dist_au * AU_M
    solid_angle = math.pi * (radius_m / d_m) ** 2
    b1 = planck_b_nu(W1_LAMBDA_M, temp_k)
    b2 = planck_b_nu(W2_LAMBDA_M, temp_k)
    f1_jy = (emissivity * solid_angle * b1) / JY_TO_SI
    f2_jy = (emissivity * solid_angle * b2) / JY_TO_SI
    w1_mag = -2.5 * math.log10(f1_jy / W1_F0_JY) if f1_jy > 0.0 else float("inf")
    w2_mag = -2.5 * math.log10(f2_jy / W2_F0_JY) if f2_jy > 0.0 else float("inf")
    l_th_w = 4.0 * math.pi * (radius_m ** 2) * emissivity * SIGMA_SB * (temp_k ** 4)
    return w1_mag, w2_mag, l_th_w


def blackbody_w1_minus_w2(temp_k: float) -> float:
    """Exact Vega W1 - W2 color (mag) for a blackbody of temperature temp_k."""
    b1 = planck_b_nu(W1_LAMBDA_M, temp_k)
    b2 = planck_b_nu(W2_LAMBDA_M, temp_k)
    if b1 <= 0.0 or b2 <= 0.0:
        return float("inf")
    return -2.5 * math.log10((b1 / W1_F0_JY) / (b2 / W2_F0_JY))


def radius_and_luminosity_from_w2(
    w2_mag: float,
    temp_k: float,
    dist_au: float,
    emissivity: float = 1.0,
) -> Tuple[float, float]:
    """Invert a W2 magnitude limit to effective radius (m) and thermal luminosity (W)."""
    f2_si = W2_F0_JY * (10.0 ** (-0.4 * w2_mag)) * JY_TO_SI
    b2 = planck_b_nu(W2_LAMBDA_M, temp_k)
    if b2 <= 0.0:
        return float("inf"), float("inf")
    d_m = dist_au * AU_M
    r_eff_m = d_m * math.sqrt(f2_si / (emissivity * math.pi * b2))
    l_th_w = 4.0 * math.pi * (r_eff_m ** 2) * emissivity * SIGMA_SB * (temp_k ** 4)
    return r_eff_m, l_th_w


def parallax_arcsec(dist_au: float) -> float:
    """Annual trigonometric parallax in arcseconds for heliocentric distance in AU."""
    return ARCSEC_PER_RAD / dist_au


def ssb_reflex_arcsec(dist_au: float, ssb_offset_au: float = SSB_MAX_OFFSET_AU) -> float:
    """Maximum angular shift of the SGL focal line due to Solar System Barycenter reflex."""
    return (ssb_offset_au / dist_au) * ARCSEC_PER_RAD


def thermal_color_temp_estimate(w1_minus_w2: float) -> float:
    """Invert observed Vega W1-W2 color to approximate blackbody temperature (K) via bisection."""
    if not math.isfinite(w1_minus_w2):
        return float("nan")
    if w1_minus_w2 <= blackbody_w1_minus_w2(10000.0):
        return 10000.0
    if w1_minus_w2 >= blackbody_w1_minus_w2(150.0):
        return 150.0
    lo, hi = 150.0, 10000.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if blackbody_w1_minus_w2(mid) > w1_minus_w2:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
