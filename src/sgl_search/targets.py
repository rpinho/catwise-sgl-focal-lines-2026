"""Exact astrometry and SGL focal-line antipodal coordinates for the 10 nearest stellar systems.

All J2000 ICRS positions and proper motions are sourced directly from CDS/SIMBAD
(Gaia DR3 / Hipparcos / Lazorenko+2018 / Kirkpatrick+2021).
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import List, Tuple
import numpy as np

# CatWISE2020 reference epoch: MJD 57170.0 = J2015.405 (Marocco et al. 2021)
CATWISE_EPOCH_YR = 2015.405
J2000_EPOCH_YR = 2000.0
DELTA_T_YR = CATWISE_EPOCH_YR - J2000_EPOCH_YR

# J2000 mean obliquity of the ecliptic (IAU 2006 / Lieske et al.)
OBLIQUITY_J2000_DEG = 23.439291111
OBLIQUITY_J2000_RAD = math.radians(OBLIQUITY_J2000_DEG)

# Arcseconds per radian
ARCSEC_PER_RAD = 206264.80624709636

# Standard ICRS -> Galactic rotation matrix (Hipparcos / Gaia DR3, ESA 1997)
ICRS_TO_GAL = np.array([
    [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
    [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
    [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
], dtype=np.float64)


@dataclass(frozen=True)
class StarSystem:
    """Primary astrometric data (ICRS J2000) for a nearby star system."""
    key: str
    name: str
    system_rank: int
    ra_j2000_deg: float
    dec_j2000_deg: float
    pmra_mas_yr: float   # mu_alpha * cos(dec) in mas/yr
    pmdec_mas_yr: float  # mu_delta in mas/yr
    dist_pc: float
    astrometry_ref: str


@dataclass(frozen=True)
class FocalLineCone:
    """An on-line SGL focal-line target cone or matched off-line control cone."""
    cone_id: str
    star_key: str
    star_name: str
    kind: str  # "target" | "control_minus15" | "control_plus15"
    ra_deg: float
    dec_deg: float
    elon_deg: float
    elat_deg: float
    glon_deg: float
    glat_deg: float
    expected_pmra_arcsec_yr: float   # antipodal focal-line PM in arcsec/yr
    expected_pmdec_arcsec_yr: float  # antipodal focal-line PM in arcsec/yr
    radius_arcsec: float


# The 10 nearest stellar systems (11 focal-line cones: Alpha Cen AB and Proxima Cen
# are separated by 2.18 deg on the sky, so both focal lines are included; binaries
# separated by <10 arcsec share a single cone).
NEAREST_10_SYSTEMS: Tuple[StarSystem, ...] = (
    StarSystem(
        key="proxima_cen",
        name="Proxima Centauri",
        system_rank=1,
        ra_j2000_deg=217.42894222,
        dec_j2000_deg=-62.67949019,
        pmra_mas_yr=-3781.741,
        pmdec_mas_yr=769.465,
        dist_pc=1.3012,
        astrometry_ref="Gaia DR3 / SIMBAD (2020yCat.1350....0G)",
    ),
    StarSystem(
        key="alpha_cen_ab",
        name="Alpha Centauri AB",
        system_rank=1,
        ra_j2000_deg=219.90208333,
        dec_j2000_deg=-60.83397222,
        pmra_mas_yr=-3608.0,
        pmdec_mas_yr=686.0,
        dist_pc=1.339,
        astrometry_ref="Hipparcos / SIMBAD",
    ),
    StarSystem(
        key="barnards_star",
        name="Barnard's Star",
        system_rank=2,
        ra_j2000_deg=269.45207696,
        dec_j2000_deg=4.69336497,
        pmra_mas_yr=-801.551,
        pmdec_mas_yr=10362.394,
        dist_pc=1.8282,
        astrometry_ref="Gaia DR3 / SIMBAD (2020yCat.1350....0G)",
    ),
    StarSystem(
        key="luhman_16",
        name="Luhman 16 AB",
        system_rank=3,
        ra_j2000_deg=162.32881400,
        dec_j2000_deg=-53.31946600,
        pmra_mas_yr=-2767.502,
        pmdec_mas_yr=356.856,
        dist_pc=1.996,
        astrometry_ref="Lazorenko & Sahlmann 2018 / SIMBAD",
    ),
    StarSystem(
        key="wise_0855",
        name="WISE 0855-0714",
        system_rank=4,
        ra_j2000_deg=133.81890825,
        dec_j2000_deg=-7.24704800,
        pmra_mas_yr=-8123.7,
        pmdec_mas_yr=673.2,
        dist_pc=2.278,
        astrometry_ref="Kirkpatrick et al. 2021 / SIMBAD",
    ),
    StarSystem(
        key="wolf_359",
        name="Wolf 359",
        system_rank=5,
        ra_j2000_deg=164.12050363,
        dec_j2000_deg=7.01472313,
        pmra_mas_yr=-3866.338,
        pmdec_mas_yr=-2699.215,
        dist_pc=2.4086,
        astrometry_ref="Gaia DR3 / SIMBAD (2020yCat.1350....0G)",
    ),
    StarSystem(
        key="lalande_21185",
        name="Lalande 21185",
        system_rank=6,
        ra_j2000_deg=165.83414508,
        dec_j2000_deg=35.96988227,
        pmra_mas_yr=-580.057,
        pmdec_mas_yr=-4776.589,
        dist_pc=2.5461,
        astrometry_ref="Gaia DR3 / SIMBAD (2020yCat.1350....0G)",
    ),
    StarSystem(
        key="sirius",
        name="Sirius AB",
        system_rank=7,
        ra_j2000_deg=101.28715533,
        dec_j2000_deg=-16.71611586,
        pmra_mas_yr=-546.01,
        pmdec_mas_yr=-1223.07,
        dist_pc=2.6371,
        astrometry_ref="van Leeuwen 2007 / SIMBAD",
    ),
    StarSystem(
        key="luyten_726_8",
        name="Luyten 726-8 (BL/UV Cet)",
        system_rank=8,
        ra_j2000_deg=24.75628120,
        dec_j2000_deg=-17.95049843,
        pmra_mas_yr=3282.005,
        pmdec_mas_yr=564.224,
        dist_pc=2.676,
        astrometry_ref="Gaia DR3 / SIMBAD (mean of BL Cet & UV Cet)",
    ),
    StarSystem(
        key="ross_154",
        name="Ross 154",
        system_rank=9,
        ra_j2000_deg=282.45568240,
        dec_j2000_deg=-23.83623538,
        pmra_mas_yr=639.368,
        pmdec_mas_yr=-193.958,
        dist_pc=2.9760,
        astrometry_ref="Gaia DR3 / SIMBAD (2020yCat.1350....0G)",
    ),
    StarSystem(
        key="ross_248",
        name="Ross 248",
        system_rank=10,
        ra_j2000_deg=355.47931792,
        dec_j2000_deg=44.17744970,
        pmra_mas_yr=112.527,
        pmdec_mas_yr=-1591.650,
        dist_pc=3.1597,
        astrometry_ref="Gaia DR3 / SIMBAD (2020yCat.1350....0G)",
    ),
)


def sph_to_vec(ra_deg: float, dec_deg: float) -> np.ndarray:
    """Convert spherical (ra, dec) in degrees to 3D unit vector."""
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    cd = math.cos(dec)
    return np.array([cd * math.cos(ra), cd * math.sin(ra), math.sin(dec)], dtype=np.float64)


def vec_to_sph(v: np.ndarray) -> Tuple[float, float]:
    """Convert 3D unit vector to (lon_deg in [0, 360), lat_deg in [-90, 90])."""
    v = np.asarray(v, dtype=np.float64)
    v = v / np.linalg.norm(v)
    ra = math.degrees(math.atan2(v[1], v[0])) % 360.0
    dec = math.degrees(math.asin(np.clip(v[2], -1.0, 1.0)))
    return ra, dec


def tangent_basis(ra_deg: float, dec_deg: float) -> Tuple[np.ndarray, np.ndarray]:
    """Orthonormal tangent vectors (e_ra, e_dec) at (ra_deg, dec_deg)."""
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    e_ra = np.array([-math.sin(ra), math.cos(ra), 0.0], dtype=np.float64)
    e_dec = np.array([
        -math.sin(dec) * math.cos(ra),
        -math.sin(dec) * math.sin(ra),
        math.cos(dec),
    ], dtype=np.float64)
    return e_ra, e_dec


def propagate_star_to_epoch(
    ra_deg: float,
    dec_deg: float,
    pmra_mas_yr: float,
    pmdec_mas_yr: float,
    dt_yr: float = DELTA_T_YR,
) -> Tuple[np.ndarray, np.ndarray]:
    """Exact geodesic propagation of unit vector and angular velocity on S^2.

    Returns (u_t, du_dt_rad_yr) at epoch J2000 + dt_yr.
    """
    u0 = sph_to_vec(ra_deg, dec_deg)
    e_ra, e_dec = tangent_basis(ra_deg, dec_deg)
    pmra_rad_yr = (pmra_mas_yr * 1e-3) / ARCSEC_PER_RAD
    pmdec_rad_yr = (pmdec_mas_yr * 1e-3) / ARCSEC_PER_RAD
    mu_vec = pmra_rad_yr * e_ra + pmdec_rad_yr * e_dec
    mu_norm = float(np.linalg.norm(mu_vec))
    if mu_norm == 0.0 or dt_yr == 0.0:
        return u0, mu_vec
    theta = mu_norm * dt_yr
    u_t = u0 * math.cos(theta) + (mu_vec / mu_norm) * math.sin(theta)
    du_dt = -u0 * (mu_norm * math.sin(theta)) + mu_vec * math.cos(theta)
    return u_t / np.linalg.norm(u_t), du_dt


def compute_antipode(star: StarSystem, dt_yr: float = DELTA_T_YR) -> Tuple[float, float, float, float]:
    """Compute exact antipodal (ra_A, dec_A, pmra_A_arcsec_yr, pmdec_A_arcsec_yr) at J2000 + dt_yr.

    Note: for antipode u_A = -u_S, du_A/dt = -du_S/dt, which yields
    pmra_A = +pmra_S and pmdec_A = -pmdec_S (verified via 3D tangent projection).
    """
    u_s, du_s = propagate_star_to_epoch(
        star.ra_j2000_deg, star.dec_j2000_deg,
        star.pmra_mas_yr, star.pmdec_mas_yr,
        dt_yr=dt_yr,
    )
    u_a = -u_s
    du_a = -du_s
    ra_a, dec_a = vec_to_sph(u_a)
    e_ra_a, e_dec_a = tangent_basis(ra_a, dec_a)
    pmra_a = float(np.dot(du_a, e_ra_a)) * ARCSEC_PER_RAD
    pmdec_a = float(np.dot(du_a, e_dec_a)) * ARCSEC_PER_RAD
    return ra_a, dec_a, pmra_a, pmdec_a


def eq_to_ecl(ra_deg: float, dec_deg: float) -> Tuple[float, float]:
    """Convert ICRS (ra, dec) to J2000 mean ecliptic (elon, elat) in degrees."""
    v = sph_to_vec(ra_deg, dec_deg)
    ce = math.cos(OBLIQUITY_J2000_RAD)
    se = math.sin(OBLIQUITY_J2000_RAD)
    v_ecl = np.array([v[0], v[1] * ce + v[2] * se, -v[1] * se + v[2] * ce], dtype=np.float64)
    return vec_to_sph(v_ecl)


def ecl_to_eq(elon_deg: float, elat_deg: float) -> Tuple[float, float]:
    """Convert J2000 mean ecliptic (elon, elat) to ICRS (ra, dec) in degrees."""
    v_ecl = sph_to_vec(elon_deg, elat_deg)
    ce = math.cos(OBLIQUITY_J2000_RAD)
    se = math.sin(OBLIQUITY_J2000_RAD)
    v_eq = np.array([v_ecl[0], v_ecl[1] * ce - v_ecl[2] * se, v_ecl[1] * se + v_ecl[2] * ce], dtype=np.float64)
    return vec_to_sph(v_eq)


def eq_to_gal(ra_deg: float, dec_deg: float) -> Tuple[float, float]:
    """Convert ICRS (ra, dec) to Galactic (l, b) in degrees."""
    v = sph_to_vec(ra_deg, dec_deg)
    v_gal = ICRS_TO_GAL @ v
    return vec_to_sph(v_gal)


def angular_separation_arcsec(ra1_deg: float, dec1_deg: float, ra2_deg: float, dec2_deg: float) -> float:
    """Exact great-circle angular separation in arcseconds via dot product / atan2."""
    v1 = sph_to_vec(ra1_deg, dec1_deg)
    v2 = sph_to_vec(ra2_deg, dec2_deg)
    cross_norm = float(np.linalg.norm(np.cross(v1, v2)))
    dot_val = float(np.dot(v1, v2))
    return math.atan2(cross_norm, dot_val) * ARCSEC_PER_RAD


def build_all_cones(radius_arcsec: float = 450.0, control_dlon_deg: float = 15.0) -> List[FocalLineCone]:
    """Build all 11 on-line SGL target cones and 22 matched +/-15 deg ecliptic-longitude control cones."""
    cones: List[FocalLineCone] = []
    for star in NEAREST_10_SYSTEMS:
        ra_a, dec_a, pmra_a, pmdec_a = compute_antipode(star)
        elon_a, elat_a = eq_to_ecl(ra_a, dec_a)
        glon_a, glat_a = eq_to_gal(ra_a, dec_a)
        cones.append(FocalLineCone(
            cone_id=f"{star.key}__target",
            star_key=star.key,
            star_name=star.name,
            kind="target",
            ra_deg=ra_a,
            dec_deg=dec_a,
            elon_deg=elon_a,
            elat_deg=elat_a,
            glon_deg=glon_a,
            glat_deg=glat_a,
            expected_pmra_arcsec_yr=pmra_a,
            expected_pmdec_arcsec_yr=pmdec_a,
            radius_arcsec=radius_arcsec,
        ))
        for sign, suffix in ((-1.0, "control_minus15"), (+1.0, "control_plus15")):
            elon_c = (elon_a + sign * control_dlon_deg) % 360.0
            elat_c = elat_a
            ra_c, dec_c = ecl_to_eq(elon_c, elat_c)
            glon_c, glat_c = eq_to_gal(ra_c, dec_c)
            cones.append(FocalLineCone(
                cone_id=f"{star.key}__{suffix}",
                star_key=star.key,
                star_name=star.name,
                kind=suffix,
                ra_deg=ra_c,
                dec_deg=dec_c,
                elon_deg=elon_c,
                elat_deg=elat_c,
                glon_deg=glon_c,
                glat_deg=glat_c,
                expected_pmra_arcsec_yr=pmra_a,
                expected_pmdec_arcsec_yr=pmdec_a,
                radius_arcsec=radius_arcsec,
            ))
    return cones
