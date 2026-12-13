"""Three genuinely independent detectors for SGL focal-line probes in CatWISE2020.

Model A (KinematicSGLDetector):
    Purely astrometric/kinematic proper-motion + ecliptic-parallax consistency filter.
Model B (ThermalVetterDetector):
    Mid-IR W1-W2 blackbody color + CatWISE2020 artifact/blending vetter (+ minimal motion).
Model C (PoissonExcessLimitModel):
    Population-level Poisson excess likelihood ratio (Li & Ma 1983) under equal-area
    and crowding-normalized nulls, plus completeness-corrected 95% CL thermal luminosity
    and effective probe-radius upper limits at 550-1000 AU.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Dict, List, Optional, Sequence, Tuple
import numpy as np
from scipy import stats

from sgl_search.physics import (
    blackbody_w1_minus_w2,
    radius_and_luminosity_from_w2,
    thermal_color_temp_estimate,
)
from sgl_search.targets import FocalLineCone


def _finite(val: object) -> bool:
    return isinstance(val, (int, float)) and math.isfinite(float(val))


def _f(rec: Dict[str, object], key: str, default: float = float("nan")) -> float:
    v = rec.get(key, default)
    try:
        fv = float(v)  # type: ignore[arg-type]
        return fv
    except (TypeError, ValueError):
        return default


def _s(rec: Dict[str, object], key: str) -> str:
    v = rec.get(key, "")
    return "" if v is None else str(v).strip()


def pm_snr(rec: Dict[str, object]) -> float:
    """Combined proper-motion signal-to-noise ratio sqrt((pmra/sig)^2 + (pmdec/sig)^2)."""
    pmra = _f(rec, "pmra")
    pmdec = _f(rec, "pmdec")
    sra = _f(rec, "sigpmra")
    sdec = _f(rec, "sigpmdec")
    if not (math.isfinite(pmra) and math.isfinite(pmdec) and math.isfinite(sra) and math.isfinite(sdec)):
        return 0.0
    if sra <= 0.0 or sdec <= 0.0:
        return 0.0
    return math.hypot(pmra / sra, pmdec / sdec)


def pm_mag(rec: Dict[str, object]) -> float:
    """Total proper motion magnitude in arcsec/yr."""
    pmra = _f(rec, "pmra")
    pmdec = _f(rec, "pmdec")
    if not (math.isfinite(pmra) and math.isfinite(pmdec)):
        return 0.0
    return math.hypot(pmra, pmdec)


def is_clean_artifact(rec: Dict[str, object], max_nb: int = 2, max_rchi2: float = 10.0, min_cov: float = 6.0) -> bool:
    """CatWISE2020 artifact, saturation, coverage, and blending vetter."""
    ab = _s(rec, "ab_flags")
    if ab not in ("00", ""):
        return False
    cc = _s(rec, "cc_flags")
    if cc not in ("0000", ""):
        return False
    w1sat = _f(rec, "w1sat", 0.0)
    w2sat = _f(rec, "w2sat", 0.0)
    if (math.isfinite(w1sat) and w1sat >= 0.05) or (math.isfinite(w2sat) and w2sat >= 0.05):
        return False
    w2cov = _f(rec, "w2cov", 0.0)
    if not math.isfinite(w2cov) or w2cov < min_cov:
        return False
    w2rchi2 = _f(rec, "w2rchi2_pm", float("nan"))
    if math.isfinite(w2rchi2) and w2rchi2 > max_rchi2:
        return False
    nb = rec.get("nb", 1)
    try:
        nb_i = int(nb)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        nb_i = 1
    if nb_i > max_nb:
        return False
    return True


@dataclass(frozen=True)
class ModelAConfig:
    """Frozen hyperparameters for Model A (Kinematic SGL Detector)."""
    min_pm_snr: float = 7.0
    min_pm_arcsec_yr: float = 0.25
    max_sigpm_arcsec_yr: float = 0.20
    min_band_snr: float = 5.0
    max_rchi2_pm: float = 3.0
    max_nb: int = 1
    # Matched focal-line vector channel
    vec_cos_min: float = 0.85
    vec_mag_ratio_min: float = 0.50
    vec_mag_ratio_max: float = 2.00
    # Ecliptic parallax consistency channel (for arbitrary PM direction)
    min_delon_snr: float = 5.0
    max_delat_to_delon_ratio: float = 0.75
    require_clean_ab: bool = True


class KinematicSGLDetector:
    """Model A: High-significance proper-motion + ecliptic-parallax / focal-line vector detector."""

    def __init__(self, config: Optional[ModelAConfig] = None) -> None:
        self.cfg = config or ModelAConfig()

    def score_record(self, rec: Dict[str, object], cone: FocalLineCone) -> Dict[str, object]:
        snr_mu = pm_snr(rec)
        mu = pm_mag(rec)
        sra = _f(rec, "sigpmra")
        sdec = _f(rec, "sigpmdec")
        w1snr = _f(rec, "w1snr_pm", 0.0)
        w2snr = _f(rec, "w2snr_pm", 0.0)
        best_snr = max(w1snr if math.isfinite(w1snr) else 0.0, w2snr if math.isfinite(w2snr) else 0.0)
        rchi2 = _f(rec, "rchi2_pm", 1.0)
        try:
            nb_i = int(rec.get("nb", 1))  # type: ignore[arg-type]
        except (TypeError, ValueError):
            nb_i = 1

        ab_ok = (not self.cfg.require_clean_ab) or (_s(rec, "ab_flags") in ("00", ""))
        psf_ok = (not math.isfinite(rchi2) or rchi2 <= self.cfg.max_rchi2_pm) and (nb_i <= self.cfg.max_nb)
        base_ok = (
            ab_ok
            and psf_ok
            and snr_mu >= self.cfg.min_pm_snr
            and mu >= self.cfg.min_pm_arcsec_yr
            and math.isfinite(sra) and math.isfinite(sdec)
            and sra <= self.cfg.max_sigpm_arcsec_yr
            and sdec <= self.cfg.max_sigpm_arcsec_yr
            and best_snr >= self.cfg.min_band_snr
        )

        # Channel A1: Proper motion vector aligned with antipodal focal-line motion
        exp_ra = cone.expected_pmra_arcsec_yr
        exp_dec = cone.expected_pmdec_arcsec_yr
        exp_mag = math.hypot(exp_ra, exp_dec)
        pmra = _f(rec, "pmra", 0.0)
        pmdec = _f(rec, "pmdec", 0.0)
        if base_ok and exp_mag > 0.0 and mu > 0.0:
            cos_ang = (pmra * exp_ra + pmdec * exp_dec) / (mu * exp_mag)
            ratio = mu / exp_mag
            vec_match = (
                cos_ang >= self.cfg.vec_cos_min
                and self.cfg.vec_mag_ratio_min <= ratio <= self.cfg.vec_mag_ratio_max
            )
        else:
            cos_ang = float("nan")
            ratio = float("nan")
            vec_match = False

        # Channel A2: High-PM + ecliptic-longitude parallax signature (|delon| > |delat|)
        delon = _f(rec, "delon")
        delat = _f(rec, "delat")
        delonsnr = _f(rec, "delonsnr")
        par_pm = _f(rec, "par_pm")
        par_pmsig = _f(rec, "par_pmsig")
        par_snr = (par_pm / par_pmsig) if (math.isfinite(par_pm) and math.isfinite(par_pmsig) and par_pmsig > 0.0) else 0.0

        ecl_parallax_ok = False
        if base_ok and math.isfinite(delonsnr) and math.isfinite(delon) and math.isfinite(delat):
            if delonsnr >= self.cfg.min_delon_snr and abs(delon) > 0.0:
                if abs(delat) / abs(delon) <= self.cfg.max_delat_to_delon_ratio:
                    ecl_parallax_ok = True
        if base_ok and par_snr >= self.cfg.min_delon_snr:
            ecl_parallax_ok = True

        detected = bool(vec_match or ecl_parallax_ok)
        return {
            "detected": detected,
            "vec_match": vec_match,
            "ecl_parallax_ok": ecl_parallax_ok,
            "pm_snr": snr_mu,
            "pm_mag": mu,
            "cos_ang": cos_ang,
            "mag_ratio": ratio,
            "delonsnr": delonsnr,
            "par_snr": par_snr,
        }

    def run_cone(self, records: Sequence[Dict[str, object]], cone: FocalLineCone) -> List[Dict[str, object]]:
        hits: List[Dict[str, object]] = []
        for rec in records:
            res = self.score_record(rec, cone)
            if res["detected"]:
                hits.append({**rec, "_model_a": res})
        return hits


@dataclass(frozen=True)
class ModelBConfig:
    """Frozen hyperparameters for Model B (Thermal Blackbody Color + Artifact Vetter)."""
    min_w2_snr: float = 5.0
    min_w1_minus_w2: float = 0.70   # T <= ~1200 K blackbody; rejects >99.9% of normal stars
    w1_dropout_snr_max: float = 3.0 # W2-only cold thermal source (T <= ~350 K)
    min_pm_snr: float = 7.0
    min_pm_arcsec_yr: float = 0.25
    max_sigpm_arcsec_yr: float = 0.20
    max_nb: int = 1
    max_rchi2: float = 3.0
    min_cov: float = 6.0


class ThermalVetterDetector:
    """Model B: W1-W2 thermal blackbody color + strict CatWISE2020 artifact/blending vetter."""

    def __init__(self, config: Optional[ModelBConfig] = None) -> None:
        self.cfg = config or ModelBConfig()

    def score_record(self, rec: Dict[str, object]) -> Dict[str, object]:
        clean = is_clean_artifact(
            rec,
            max_nb=self.cfg.max_nb,
            max_rchi2=self.cfg.max_rchi2,
            min_cov=self.cfg.min_cov,
        )
        w2snr = _f(rec, "w2snr_pm")
        w1snr = _f(rec, "w1snr_pm")
        w1 = _f(rec, "w1mpro_pm")
        w2 = _f(rec, "w2mpro_pm")
        snr_mu = pm_snr(rec)
        mu = pm_mag(rec)
        sra = _f(rec, "sigpmra")
        sdec = _f(rec, "sigpmdec")

        motion_ok = (
            snr_mu >= self.cfg.min_pm_snr
            and mu >= self.cfg.min_pm_arcsec_yr
            and math.isfinite(sra) and math.isfinite(sdec)
            and sra <= self.cfg.max_sigpm_arcsec_yr
            and sdec <= self.cfg.max_sigpm_arcsec_yr
        )

        w2_ok = math.isfinite(w2snr) and w2snr >= self.cfg.min_w2_snr and math.isfinite(w2)
        w1_w2 = (w1 - w2) if (math.isfinite(w1) and math.isfinite(w2)) else float("nan")

        is_w1_dropout = w2_ok and (not math.isfinite(w1snr) or w1snr < self.cfg.w1_dropout_snr_max)
        is_red_bb = w2_ok and math.isfinite(w1_w2) and (w1_w2 >= self.cfg.min_w1_minus_w2)
        thermal_ok = is_red_bb or is_w1_dropout

        t_est = thermal_color_temp_estimate(w1_w2) if math.isfinite(w1_w2) else 300.0
        detected = bool(clean and motion_ok and thermal_ok)
        return {
            "detected": detected,
            "clean": clean,
            "motion_ok": motion_ok,
            "thermal_ok": thermal_ok,
            "is_w1_dropout": is_w1_dropout,
            "w1_minus_w2": w1_w2,
            "temp_est_k": t_est,
            "pm_snr": snr_mu,
            "pm_mag": mu,
        }

    def run_cone(self, records: Sequence[Dict[str, object]]) -> List[Dict[str, object]]:
        hits: List[Dict[str, object]] = []
        for rec in records:
            res = self.score_record(rec)
            if res["detected"]:
                hits.append({**rec, "_model_b": res})
        return hits


class PoissonExcessLimitModel:
    """Model C: Li & Ma (1983) Poisson excess likelihood ratio + 95% CL upper limits."""

    @staticmethod
    def li_ma_excess(n_on: int, n_off: int, alpha: float) -> Dict[str, float]:
        """Exact Li & Ma (1983, ApJ 272, 317) Eq. 17 likelihood ratio significance & one-sided p-value.

        alpha = exposure_on / exposure_off (e.g., 0.5 for 11 target cones vs 22 control cones).
        """
        if alpha <= 0.0:
            raise ValueError("alpha must be positive")
        expected_bg = alpha * n_off
        excess = n_on - expected_bg

        # Exact one-sided binomial test conditioned on n_tot = n_on + n_off with p0 = alpha / (1 + alpha)
        n_tot = n_on + n_off
        p0 = alpha / (1.0 + alpha)
        if n_tot == 0:
            p_value = 1.0
            s_lm = 0.0
            two_dlnl = 0.0
        else:
            p_value = float(stats.binomtest(n_on, n_tot, p=p0, alternative="greater").pvalue)
            t1 = 0.0
            if n_on > 0:
                t1 = n_on * math.log(((1.0 + alpha) / alpha) * (n_on / n_tot))
            t2 = 0.0
            if n_off > 0:
                t2 = n_off * math.log((1.0 + alpha) * (n_off / n_tot))
            two_dlnl = max(0.0, 2.0 * (t1 + t2))
            s_lm = math.sqrt(two_dlnl) * (1.0 if excess >= 0.0 else -1.0)

        return {
            "n_on": float(n_on),
            "n_off": float(n_off),
            "alpha": float(alpha),
            "expected_bg": float(expected_bg),
            "excess": float(excess),
            "two_delta_lnL": float(two_dlnl),
            "sigma_lima": float(s_lm),
            "p_value_one_sided": float(p_value),
        }

    @staticmethod
    def poisson_upper_limit_95(n_on: int, expected_bg: float, cl: float = 0.95) -> float:
        """Conservative 95% CL upper limit on signal mean mu given n_on observed and background b.

        Uses exact Roe & Woodroofe / Bayesian flat-prior truncated Poisson upper bound:
        P(N <= n_on | mu + b) / P(N <= n_on | b) = 1 - cl.
        For n_on = 0, this reduces identically to -ln(1 - cl) = 2.99573 regardless of b.
        """
        alpha_tail = 1.0 - cl
        if n_on == 0:
            return -math.log(alpha_tail)
        denom = float(stats.poisson.cdf(n_on, max(expected_bg, 0.0)))
        target = alpha_tail * denom
        # Solve poisson.cdf(n_on, mu + b) == target for mu >= 0 by bisection
        lo = 0.0
        hi = max(10.0, float(n_on) + 10.0 * math.sqrt(n_on + 1.0))
        while float(stats.poisson.cdf(n_on, hi + expected_bg)) > target:
            hi *= 2.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if float(stats.poisson.cdf(n_on, mid + expected_bg)) > target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    @staticmethod
    def compute_physical_upper_limits(
        w2_mag_90pct: float,
        completeness_at_limit: float,
        n_on: int,
        expected_bg: float,
        n_cones: int = 11,
        temps_k: Sequence[float] = (300.0, 500.0, 800.0, 1200.0),
        dists_au: Sequence[float] = (550.0, 1000.0),
    ) -> Dict[str, object]:
        """Compute completeness-corrected 95% CL upper limits on occupancy, R_eff, and L_th."""
        mu_95 = PoissonExcessLimitModel.poisson_upper_limit_95(n_on, expected_bg, cl=0.95)
        eff_cones = max(1e-9, n_cones * completeness_at_limit)
        rate_per_focal_line_95 = mu_95 / eff_cones

        grid: List[Dict[str, float]] = []
        for d_au in dists_au:
            for t_k in temps_k:
                r_m, l_w = radius_and_luminosity_from_w2(w2_mag_90pct, t_k, d_au)
                grid.append({
                    "dist_au": float(d_au),
                    "temp_k": float(t_k),
                    "w2_limit_mag": float(w2_mag_90pct),
                    "r_eff_95_m": float(r_m),
                    "l_th_95_w": float(l_w),
                    "w1_minus_w2_bb": float(blackbody_w1_minus_w2(t_k)),
                })
        return {
            "n_on": n_on,
            "expected_bg": expected_bg,
            "mu_95_total": mu_95,
            "completeness": completeness_at_limit,
            "rate_per_focal_line_95": rate_per_focal_line_95,
            "w2_mag_90pct": w2_mag_90pct,
            "physical_grid": grid,
        }
