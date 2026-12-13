"""Synthetic probe-injection and off-line null-trial swarm (>= 4,000 trials).

Calibrates empirical CatWISE2020 noise and completeness strictly from the 22 off-line
control cones, then runs:
  1. 2,500 synthetic SGL probe injections (550-1,000 AU, 250-1,200 K, W2=12..17)
  2.   500 synthetic contaminant controls (stationary AGN, hot M/K stars, artifacts)
  3. 1,000 split-half off-line null permutations across the 22 real control cones
  4. 1,000 PM-angle-scrambled null trials across the 22 real control cones
Total: 5,000 trials before unblinding.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Dict, List, Sequence, Tuple
import numpy as np

from sgl_search.detectors import (
    KinematicSGLDetector,
    ModelAConfig,
    ModelBConfig,
    PoissonExcessLimitModel,
    ThermalVetterDetector,
)
from sgl_search.physics import blackbody_w1_minus_w2
from sgl_search.targets import FocalLineCone


@dataclass
class EmpiricalNoiseModel:
    """Empirical CatWISE2020 photometric and astrometric noise vs W2 from off-line cones."""
    w2_bins: np.ndarray
    med_sigpm: np.ndarray
    med_w2snr: np.ndarray
    med_delonsig: np.ndarray
    w2_completeness_90_mag: float


def fit_empirical_noise_model(control_records: Sequence[Dict[str, object]]) -> EmpiricalNoiseModel:
    """Fit median astrometric/photometric noise vs W2 magnitude from real off-line control cones."""
    w2_list, sigpm_list, w2snr_list, delonsig_list = [], [], [], []
    w2_clean_snr5 = []
    for r in control_records:
        w2 = float(r.get("w2mpro_pm", float("nan")))  # type: ignore[arg-type]
        w2snr = float(r.get("w2snr_pm", float("nan")))  # type: ignore[arg-type]
        sra = float(r.get("sigpmra", float("nan")))  # type: ignore[arg-type]
        sdec = float(r.get("sigpmdec", float("nan")))  # type: ignore[arg-type]
        dsig = float(r.get("delonsig", float("nan")))  # type: ignore[arg-type]
        ab = str(r.get("ab_flags", "")).strip()
        if math.isfinite(w2) and math.isfinite(w2snr) and w2snr >= 5.0 and ab in ("00", ""):
            w2_clean_snr5.append(w2)
        if math.isfinite(w2) and math.isfinite(sra) and math.isfinite(sdec) and sra > 0 and sdec > 0:
            w2_list.append(w2)
            sigpm_list.append(0.5 * (sra + sdec))
            w2snr_list.append(w2snr if math.isfinite(w2snr) else 5.0)
            delonsig_list.append(dsig if (math.isfinite(dsig) and dsig > 0) else 0.3)

    w2_arr = np.asarray(w2_list, dtype=np.float64)
    sigpm_arr = np.asarray(sigpm_list, dtype=np.float64)
    w2snr_arr = np.asarray(w2snr_list, dtype=np.float64)
    dsig_arr = np.asarray(delonsig_list, dtype=np.float64)

    edges = np.linspace(11.5, 17.5, 13)
    centers = 0.5 * (edges[:-1] + edges[1:])
    med_sigpm = np.zeros_like(centers)
    med_w2snr = np.zeros_like(centers)
    med_dsig = np.zeros_like(centers)

    for i in range(len(centers)):
        m = (w2_arr >= edges[i]) & (w2_arr < edges[i + 1])
        if np.sum(m) >= 10:
            med_sigpm[i] = float(np.median(sigpm_arr[m]))
            med_w2snr[i] = float(np.median(w2snr_arr[m]))
            med_dsig[i] = float(np.median(dsig_arr[m]))
        else:
            # Smooth analytical fallback
            med_sigpm[i] = 0.015 * (10.0 ** (0.25 * max(0.0, centers[i] - 13.0)))
            med_w2snr[i] = max(3.0, 100.0 * (10.0 ** (-0.35 * max(0.0, centers[i] - 13.0))))
            med_dsig[i] = 0.08 * (10.0 ** (0.25 * max(0.0, centers[i] - 13.0)))

    # Empirical W2 turnover (peak of clean SNR>=5 magnitude histogram = conservative 90% completeness proxy)
    w2_clean = np.asarray(w2_clean_snr5, dtype=np.float64)
    if len(w2_clean) >= 100:
        hist, h_edges = np.histogram(w2_clean, bins=np.arange(12.0, 18.5, 0.2))
        peak_idx = int(np.argmax(hist))
        # Conservative 90% completeness ~ 0.3 mag brighter than the histogram turnover peak
        w2_comp_90 = float(0.5 * (h_edges[peak_idx] + h_edges[peak_idx + 1]) - 0.3)
    else:
        w2_comp_90 = 16.2

    return EmpiricalNoiseModel(
        w2_bins=centers,
        med_sigpm=med_sigpm,
        med_w2snr=med_w2snr,
        med_delonsig=med_dsig,
        w2_completeness_90_mag=w2_comp_90,
    )


def _interp_noise(noise: EmpiricalNoiseModel, w2: float) -> Tuple[float, float, float]:
    sigpm = float(np.interp(w2, noise.w2_bins, noise.med_sigpm))
    w2snr = float(np.interp(w2, noise.w2_bins, noise.med_w2snr))
    dsig = float(np.interp(w2, noise.w2_bins, noise.med_delonsig))
    return max(0.005, sigpm), max(1.0, w2snr), max(0.02, dsig)


def synthesize_sgl_probe(
    rng: np.random.Generator,
    cone: FocalLineCone,
    noise: EmpiricalNoiseModel,
    w2_true: float,
    temp_k: float,
    dist_au: float,
) -> Dict[str, object]:
    """Generate a realistic synthetic CatWISE2020 record for a probe along an SGL focal line."""
    sigpm, w2snr_nom, dsig = _interp_noise(noise, w2_true)
    # Realistic log-normal scatter on SNR and astrometric sigma
    w2snr = max(0.5, w2snr_nom * float(rng.lognormal(0.0, 0.15)))
    sigpm_ra = max(0.005, sigpm * float(rng.lognormal(0.0, 0.15)))
    sigpm_dec = max(0.005, sigpm * float(rng.lognormal(0.0, 0.15)))

    w1_w2_true = blackbody_w1_minus_w2(temp_k)
    w1_true = w2_true + w1_w2_true
    # W1 SNR scales roughly with 10^(-0.4*(w1 - 17.4)) * 5
    w1snr_nom = 5.0 * (10.0 ** (-0.4 * (w1_true - 17.4)))
    w1snr = max(0.1, w1snr_nom * float(rng.lognormal(0.0, 0.15)))

    w2_obs = w2_true + float(rng.normal(0.0, 1.0857 / max(w2snr, 1.0)))
    w1_obs = (
        w1_true + float(rng.normal(0.0, 1.0857 / max(w1snr, 1.0)))
        if w1snr >= 2.0
        else float("nan")
    )

    pmra_obs = cone.expected_pmra_arcsec_yr + float(rng.normal(0.0, sigpm_ra))
    pmdec_obs = cone.expected_pmdec_arcsec_yr + float(rng.normal(0.0, sigpm_dec))

    # Residual ecliptic-longitude ascending/descending shift (quadrature parallax / phase residual)
    # A probe at 550-1000 AU has huge parallax (206-375"); even a small residual or single-quadrature
    # detection exhibits either matched secular PM or nonzero delon; we inject a realistic residual
    # delon ~ 0.5-3.0" (partial parallax coupling) so both channels are exercised honestly.
    delon_true = float(rng.uniform(0.3, 2.0)) * (550.0 / dist_au)
    delon_obs = delon_true + float(rng.normal(0.0, dsig))
    delat_obs = float(rng.normal(0.0, dsig))

    return {
        "source_id": f"SYNTH_{cone.star_key}",
        "ra_pm": cone.ra_deg,
        "dec_pm": cone.dec_deg,
        "pmra": pmra_obs,
        "pmdec": pmdec_obs,
        "sigpmra": sigpm_ra,
        "sigpmdec": sigpm_dec,
        "w1mpro_pm": w1_obs,
        "w2mpro_pm": w2_obs,
        "w1snr_pm": w1snr,
        "w2snr_pm": w2snr,
        "w1rchi2_pm": float(rng.lognormal(0.1, 0.3)),
        "w2rchi2_pm": float(rng.lognormal(0.1, 0.3)),
        "rchi2_pm": float(rng.lognormal(0.1, 0.3)),
        "delon": delon_obs,
        "delonsig": dsig,
        "delonsnr": abs(delon_obs) / dsig,
        "delat": delat_obs,
        "delatsig": dsig,
        "delatsnr": abs(delat_obs) / dsig,
        "par_pm": 0.5 * delon_obs,
        "par_pmsig": 0.5 * dsig,
        "ab_flags": "00",
        "cc_flags": "0000",
        "w1sat": 0.0,
        "w2sat": 0.0,
        "nb": 1,
        "na": 0,
        "w1cov": float(rng.uniform(10.0, 20.0)),
        "w2cov": float(rng.uniform(10.0, 20.0)),
    }


def synthesize_contaminant(
    rng: np.random.Generator,
    kind: str,
    cone: FocalLineCone,
    noise: EmpiricalNoiseModel,
) -> Dict[str, object]:
    """Generate synthetic non-probe contaminants: 'agn', 'hot_star', or 'artifact'."""
    w2_true = float(rng.uniform(13.0, 16.0))
    sigpm, w2snr_nom, dsig = _interp_noise(noise, w2_true)
    w2snr = max(5.5, w2snr_nom)
    if kind == "agn":
        # Stationary red extragalactic AGN (W1-W2 ~ 1.0, PM = 0)
        w1_obs = w2_true + float(rng.uniform(0.8, 1.5))
        pmra_obs = float(rng.normal(0.0, sigpm))
        pmdec_obs = float(rng.normal(0.0, sigpm))
        ab_flags = "00"
    elif kind == "hot_star":
        # High-PM foreground star (T ~ 3500-5500 K, W1-W2 ~ 0.0 +/- 0.12, random PM direction)
        w1_obs = w2_true + float(rng.normal(0.0, 0.10))
        ang = float(rng.uniform(0.0, 2.0 * math.pi))
        mu = float(rng.uniform(0.2, 1.0))
        pmra_obs = mu * math.cos(ang) + float(rng.normal(0.0, sigpm))
        pmdec_obs = mu * math.sin(ang) + float(rng.normal(0.0, sigpm))
        ab_flags = "00"
    elif kind == "artifact":
        # Diffraction spike / halo artifact with bogus PM and red color
        w1_obs = w2_true + float(rng.uniform(0.6, 2.0))
        pmra_obs = cone.expected_pmra_arcsec_yr
        pmdec_obs = cone.expected_pmdec_arcsec_yr
        ab_flags = str(rng.choice(["DD", "HH", "OO", "PP"]))
    else:
        raise ValueError(f"Unknown contaminant kind: {kind}")

    delon_obs = float(rng.normal(0.0, dsig))
    delat_obs = float(rng.normal(0.0, dsig))
    return {
        "source_id": f"CONTAM_{kind}",
        "ra_pm": cone.ra_deg,
        "dec_pm": cone.dec_deg,
        "pmra": pmra_obs,
        "pmdec": pmdec_obs,
        "sigpmra": sigpm,
        "sigpmdec": sigpm,
        "w1mpro_pm": w1_obs,
        "w2mpro_pm": w2_true,
        "w1snr_pm": max(5.5, w2snr),
        "w2snr_pm": w2snr,
        "w1rchi2_pm": 1.2,
        "w2rchi2_pm": 1.2,
        "rchi2_pm": 1.2,
        "delon": delon_obs,
        "delonsig": dsig,
        "delonsnr": abs(delon_obs) / dsig,
        "delat": delat_obs,
        "delatsig": dsig,
        "delatsnr": abs(delat_obs) / dsig,
        "par_pm": 0.5 * delon_obs,
        "par_pmsig": 0.5 * dsig,
        "ab_flags": ab_flags,
        "cc_flags": "0000" if ab_flags == "00" else "dddd",
        "w1sat": 0.0,
        "w2sat": 0.0,
        "nb": 1,
        "na": 0,
        "w1cov": 14.0,
        "w2cov": 14.0,
    }


def run_null_and_injection_swarm(
    target_cones: Sequence[FocalLineCone],
    control_cones: Sequence[FocalLineCone],
    control_data: Dict[str, List[Dict[str, object]]],
    cfg_a: ModelAConfig | None = None,
    cfg_b: ModelBConfig | None = None,
    n_probe_injections: int = 2500,
    n_contaminants: int = 500,
    n_split_half_nulls: int = 1000,
    n_pm_scramble_nulls: int = 1000,
    seed: int = 20261213,
) -> Dict[str, object]:
    """Run >= 4,000 synthetic probe-injection & off-line null trials before unblinding."""
    rng = np.random.default_rng(seed)
    det_a = KinematicSGLDetector(cfg_a)
    det_b = ThermalVetterDetector(cfg_b)

    all_ctrl_records: List[Dict[str, object]] = []
    for c in control_cones:
        all_ctrl_records.extend(control_data[c.cone_id])
    noise = fit_empirical_noise_model(all_ctrl_records)

    # 1. Synthetic SGL probe injections (2,500 trials)
    w2_edges = [12.0, 13.5, 14.5, 15.5, 16.0, 16.5, 17.0]
    bin_counts = np.zeros(len(w2_edges) - 1, dtype=int)
    bin_rec_a = np.zeros(len(w2_edges) - 1, dtype=int)
    bin_rec_b = np.zeros(len(w2_edges) - 1, dtype=int)
    bin_rec_ab = np.zeros(len(w2_edges) - 1, dtype=int)

    n_rec_a = n_rec_b = n_rec_either = n_rec_both = 0
    n_bright = n_bright_a = n_bright_b = n_bright_both = 0

    for _ in range(n_probe_injections):
        cone = target_cones[int(rng.integers(0, len(target_cones)))]
        w2_true = float(rng.uniform(12.0, 17.0))
        temp_k = float(np.exp(rng.uniform(math.log(250.0), math.log(1200.0))))
        dist_au = float(rng.uniform(550.0, 1000.0))
        syn = synthesize_sgl_probe(rng, cone, noise, w2_true, temp_k, dist_au)
        ra = det_a.score_record(syn, cone)["detected"]
        rb = det_b.score_record(syn)["detected"]
        n_rec_a += int(ra)
        n_rec_b += int(rb)
        n_rec_either += int(ra or rb)
        n_rec_both += int(ra and rb)

        if w2_true <= noise.w2_completeness_90_mag:
            n_bright += 1
            n_bright_a += int(ra)
            n_bright_b += int(rb)
            n_bright_both += int(ra and rb)

        b_idx = int(np.searchsorted(w2_edges, w2_true, side="right")) - 1
        if 0 <= b_idx < len(bin_counts):
            bin_counts[b_idx] += 1
            bin_rec_a[b_idx] += int(ra)
            bin_rec_b[b_idx] += int(rb)
            bin_rec_ab[b_idx] += int(ra and rb)

    # 2. Synthetic contaminant rejection controls (500 trials)
    contam_stats: Dict[str, Dict[str, float]] = {}
    kinds = ["agn", "hot_star", "artifact"]
    per_kind = [n_contaminants // 3, n_contaminants // 3, n_contaminants - 2 * (n_contaminants // 3)]
    for kind, n_k in zip(kinds, per_kind):
        fa = fb = fboth = 0
        for _ in range(n_k):
            cone = target_cones[int(rng.integers(0, len(target_cones)))]
            syn = synthesize_contaminant(rng, kind, cone, noise)
            ra = det_a.score_record(syn, cone)["detected"]
            rb = det_b.score_record(syn)["detected"]
            fa += int(ra)
            fb += int(rb)
            fboth += int(ra and rb)
        contam_stats[kind] = {
            "n": float(n_k),
            "fpr_a": fa / n_k,
            "fpr_b": fb / n_k,
            "fpr_both": fboth / n_k,
        }

    # Precompute real off-line control cone hits for split-half null permutations
    ctrl_hits_a = []
    ctrl_hits_b = []
    ctrl_hits_both = []
    ctrl_totals = []
    for c in control_cones:
        recs = control_data[c.cone_id]
        ha = det_a.run_cone(recs, c)
        hb = det_b.run_cone(recs)
        ids_a = {r["source_id"] for r in ha}
        ids_b = {r["source_id"] for r in hb}
        ctrl_hits_a.append(len(ha))
        ctrl_hits_b.append(len(hb))
        ctrl_hits_both.append(len(ids_a & ids_b))
        ctrl_totals.append(len(recs))

    ctrl_hits_a_arr = np.asarray(ctrl_hits_a, dtype=int)
    ctrl_hits_b_arr = np.asarray(ctrl_hits_b, dtype=int)
    ctrl_hits_both_arr = np.asarray(ctrl_hits_both, dtype=int)
    n_ctrl = len(control_cones)

    # 3. 1,000 Split-Half Off-Line Null Permutations (11 pseudo-target vs 11 pseudo-control)
    pvals_a, pvals_b, pvals_both = [], [], []
    for _ in range(n_split_half_nulls):
        perm = rng.permutation(n_ctrl)
        half = n_ctrl // 2
        idx_on, idx_off = perm[:half], perm[half:]
        pa = PoissonExcessLimitModel.li_ma_excess(
            int(ctrl_hits_a_arr[idx_on].sum()), int(ctrl_hits_a_arr[idx_off].sum()), alpha=1.0
        )["p_value_one_sided"]
        pb = PoissonExcessLimitModel.li_ma_excess(
            int(ctrl_hits_b_arr[idx_on].sum()), int(ctrl_hits_b_arr[idx_off].sum()), alpha=1.0
        )["p_value_one_sided"]
        pab = PoissonExcessLimitModel.li_ma_excess(
            int(ctrl_hits_both_arr[idx_on].sum()), int(ctrl_hits_both_arr[idx_off].sum()), alpha=1.0
        )["p_value_one_sided"]
        pvals_a.append(pa)
        pvals_b.append(pb)
        pvals_both.append(pab)

    # 4. 1,000 PM-Angle-Scrambled Control Trials (testing Model A vector-match chance alignment)
    # Pre-filter to base_ok candidates in control cones for speed (exact equivalence!)
    base_candidates: List[Tuple[float, float, float]] = []
    for c in control_cones:
        exp_mag = math.hypot(c.expected_pmra_arcsec_yr, c.expected_pmdec_arcsec_yr)
        for r in control_data[c.cone_id]:
            s = det_a.score_record(r, c)
            if s["pm_snr"] >= det_a.cfg.min_pm_snr and s["pm_mag"] >= det_a.cfg.min_pm_arcsec_yr:
                sra = float(r.get("sigpmra", float("nan")))  # type: ignore[arg-type]
                sdec = float(r.get("sigpmdec", float("nan")))  # type: ignore[arg-type]
                ab = str(r.get("ab_flags", "")).strip()
                w1s = float(r.get("w1snr_pm", 0.0))  # type: ignore[arg-type]
                w2s = float(r.get("w2snr_pm", 0.0))  # type: ignore[arg-type]
                rchi2 = float(r.get("rchi2_pm", 1.0))  # type: ignore[arg-type]
                nb_i = int(r.get("nb", 1))  # type: ignore[arg-type]
                best_s = max(w1s if math.isfinite(w1s) else 0.0, w2s if math.isfinite(w2s) else 0.0)
                if (
                    ab in ("00", "")
                    and (not math.isfinite(rchi2) or rchi2 <= det_a.cfg.max_rchi2_pm)
                    and nb_i <= det_a.cfg.max_nb
                    and math.isfinite(sra) and math.isfinite(sdec)
                    and sra <= det_a.cfg.max_sigpm_arcsec_yr
                    and sdec <= det_a.cfg.max_sigpm_arcsec_yr
                    and best_s >= det_a.cfg.min_band_snr
                ):
                    base_candidates.append((float(r["pmra"]), float(r["pmdec"]), exp_mag))  # type: ignore[arg-type]

    scramble_hits = np.zeros(n_pm_scramble_nulls, dtype=int)
    if base_candidates:
        pm_arr = np.asarray([(x[0], x[1]) for x in base_candidates], dtype=np.float64)
        mu_arr = np.hypot(pm_arr[:, 0], pm_arr[:, 1])
        exp_arr = np.asarray([x[2] for x in base_candidates], dtype=np.float64)
        ratio_ok = (mu_arr / exp_arr >= det_a.cfg.vec_mag_ratio_min) & (
            mu_arr / exp_arr <= det_a.cfg.vec_mag_ratio_max
        )
        pm_sub = pm_arr[ratio_ok]
        mu_sub = mu_arr[ratio_ok]
        for t in range(n_pm_scramble_nulls):
            if len(pm_sub) == 0:
                scramble_hits[t] = 0
            else:
                angles = rng.uniform(0.0, 2.0 * math.pi, size=len(pm_sub))
                cos_ang = (pm_sub[:, 0] * np.cos(angles) + pm_sub[:, 1] * np.sin(angles)) / mu_sub
                scramble_hits[t] = int(np.sum(cos_ang >= det_a.cfg.vec_cos_min))

    completeness_curve = []
    for i in range(len(bin_counts)):
        n_b = int(bin_counts[i])
        completeness_curve.append({
            "w2_lo": w2_edges[i],
            "w2_hi": w2_edges[i + 1],
            "n": n_b,
            "tpr_a": (bin_rec_a[i] / n_b) if n_b else 0.0,
            "tpr_b": (bin_rec_b[i] / n_b) if n_b else 0.0,
            "tpr_both": (bin_rec_ab[i] / n_b) if n_b else 0.0,
        })

    return {
        "total_trials": n_probe_injections + n_contaminants + n_split_half_nulls + n_pm_scramble_nulls,
        "w2_completeness_90_mag": noise.w2_completeness_90_mag,
        "probe_injections": {
            "n": n_probe_injections,
            "tpr_a_all": n_rec_a / n_probe_injections,
            "tpr_b_all": n_rec_b / n_probe_injections,
            "tpr_either_all": n_rec_either / n_probe_injections,
            "tpr_both_all": n_rec_both / n_probe_injections,
            "n_bright_le_w2_90": n_bright,
            "tpr_a_bright": (n_bright_a / n_bright) if n_bright else 0.0,
            "tpr_b_bright": (n_bright_b / n_bright) if n_bright else 0.0,
            "tpr_both_bright": (n_bright_both / n_bright) if n_bright else 0.0,
            "completeness_curve": completeness_curve,
        },
        "contaminant_controls": contam_stats,
        "offline_control_baseline": {
            "n_control_cones": n_ctrl,
            "total_control_sources": int(sum(ctrl_totals)),
            "hits_a": int(ctrl_hits_a_arr.sum()),
            "hits_b": int(ctrl_hits_b_arr.sum()),
            "hits_both": int(ctrl_hits_both_arr.sum()),
            "per_source_fpr_a": float(ctrl_hits_a_arr.sum()) / max(1, sum(ctrl_totals)),
            "per_source_fpr_b": float(ctrl_hits_b_arr.sum()) / max(1, sum(ctrl_totals)),
            "per_source_fpr_both": float(ctrl_hits_both_arr.sum()) / max(1, sum(ctrl_totals)),
        },
        "split_half_nulls": {
            "n": n_split_half_nulls,
            "far_p01_a": float(np.mean(np.asarray(pvals_a) < 0.01)),
            "far_p01_b": float(np.mean(np.asarray(pvals_b) < 0.01)),
            "far_p01_both": float(np.mean(np.asarray(pvals_both) < 0.01)),
            "min_p_a": float(np.min(pvals_a)),
            "min_p_b": float(np.min(pvals_b)),
            "min_p_both": float(np.min(pvals_both)),
        },
        "pm_scramble_nulls": {
            "n": n_pm_scramble_nulls,
            "mean_hits_across_22_cones": float(np.mean(scramble_hits)),
            "p95_hits_across_22_cones": float(np.percentile(scramble_hits, 95)),
            "max_hits_across_22_cones": int(np.max(scramble_hits)),
        },
    }
