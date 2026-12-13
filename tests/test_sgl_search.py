"""Permanent pytest regression suite for alien_sgl_focal_lines."""

from __future__ import annotations

import math
from pathlib import Path
import subprocess
import numpy as np
import pytest

from sgl_search.detectors import (
    KinematicSGLDetector,
    ModelAConfig,
    ModelBConfig,
    PoissonExcessLimitModel,
    ThermalVetterDetector,
)
from sgl_search.physics import (
    blackbody_w1_minus_w2,
    blackbody_wise_mags,
    parallax_arcsec,
    radius_and_luminosity_from_w2,
    ssb_reflex_arcsec,
    thermal_color_temp_estimate,
)
from sgl_search.tap import BlindingViolationError, assert_freeze_committed
from sgl_search.targets import (
    ICRS_TO_GAL,
    NEAREST_10_SYSTEMS,
    angular_separation_arcsec,
    build_all_cones,
    compute_antipode,
    ecl_to_eq,
    eq_to_ecl,
    propagate_star_to_epoch,
    vec_to_sph,
)


def test_antipode_exact_180_deg_and_pm_sign_law() -> None:
    """Verify exact 180 deg separation and the antipodal PM sign law: pmra_A = +pmra_S, pmdec_A = -pmdec_S."""
    for star in NEAREST_10_SYSTEMS:
        u_s, _ = propagate_star_to_epoch(
            star.ra_j2000_deg, star.dec_j2000_deg, star.pmra_mas_yr, star.pmdec_mas_yr
        )
        ra_s, dec_s = vec_to_sph(u_s)
        ra_a, dec_a, pmra_a, pmdec_a = compute_antipode(star)

        sep_deg = angular_separation_arcsec(ra_s, dec_s, ra_a, dec_a) / 3600.0
        assert abs(sep_deg - 180.0) < 1e-9

        # Regression test for the classic antipode sign trap:
        # At antipode (ra+180, -dec), e_ra flips sign while e_dec stays same,
        # so -du/dt projects to (+pmra_S, -pmdec_S) up to tiny geodesic curvature (<0.01 arcsec/yr).
        assert abs(pmra_a - (star.pmra_mas_yr * 1e-3)) < 0.01
        assert abs(pmdec_a - (-star.pmdec_mas_yr * 1e-3)) < 0.01


def test_ecliptic_and_galactic_transforms() -> None:
    """Verify exact ecliptic <-> equatorial round-trip and Galactic rotation orthogonality."""
    # Orthogonality of ICRS_TO_GAL
    ident = ICRS_TO_GAL.T @ ICRS_TO_GAL
    assert np.allclose(ident, np.eye(3), atol=1e-12)
    assert abs(np.linalg.det(ICRS_TO_GAL) - 1.0) < 1e-12

    for ra, dec in [(0.0, 0.0), (123.456, -45.678), (269.45, 4.69), (355.0, 80.0)]:
        el, eb = eq_to_ecl(ra, dec)
        ra2, dec2 = ecl_to_eq(el, eb)
        assert angular_separation_arcsec(ra, dec, ra2, dec2) < 1e-7


def test_control_cones_match_ecliptic_latitude_and_pm15_lon() -> None:
    """Every matched off-line control cone must have identical ecliptic latitude and +/-15 deg ecliptic lon."""
    cones = build_all_cones(radius_arcsec=450.0, control_dlon_deg=15.0)
    assert len(cones) == 33
    by_star = {}
    for c in cones:
        by_star.setdefault(c.star_key, {})[c.kind] = c
    assert len(by_star) == 11
    for key, d in by_star.items():
        t = d["target"]
        cm = d["control_minus15"]
        cp = d["control_plus15"]
        assert abs(cm.elat_deg - t.elat_deg) < 1e-9, key
        assert abs(cp.elat_deg - t.elat_deg) < 1e-9, key
        dlon_m = (cm.elon_deg - t.elon_deg + 180.0) % 360.0 - 180.0
        dlon_p = (cp.elon_deg - t.elon_deg + 180.0) % 360.0 - 180.0
        assert abs(dlon_m + 15.0) < 1e-9, key
        assert abs(dlon_p - 15.0) < 1e-9, key


def test_blackbody_physics_roundtrip_and_monotonicity() -> None:
    """Verify exact round-trip between W2 mag and (R_eff, L_th) and monotonic W1-W2(T)."""
    colors = [blackbody_w1_minus_w2(t) for t in (250.0, 300.0, 500.0, 800.0, 1500.0, 5000.0)]
    assert all(colors[i] > colors[i + 1] for i in range(len(colors) - 1))

    for t_k in (300.0, 500.0, 800.0):
        for d_au in (550.0, 1000.0):
            r_in = 5000.0
            w1, w2, l_in = blackbody_wise_mags(t_k, r_in, d_au)
            r_out, l_out = radius_and_luminosity_from_w2(w2, t_k, d_au)
            assert abs(r_out - r_in) / r_in < 1e-12
            assert abs(l_out - l_in) / l_in < 1e-12
            t_est = thermal_color_temp_estimate(w1 - w2)
            assert abs(t_est - t_k) < 1e-3

    # Physical parallax and SSB reflex sanity bounds
    assert abs(parallax_arcsec(550.0) - 375.0269) < 0.01
    assert abs(parallax_arcsec(1000.0) - 206.2648) < 0.01
    assert 3.0 < ssb_reflex_arcsec(550.0) < 4.5


def test_hard_blinding_guard_blocks_unfrozen_repo(tmp_path: Path) -> None:
    """Blinding guard MUST raise BlindingViolationError if FREEZE.md is absent or uncommitted."""
    subprocess.run(["git", "init", "-b", "main", str(tmp_path)], check=True, capture_output=True)
    with pytest.raises(BlindingViolationError):
        assert_freeze_committed(tmp_path)

    # Create FREEZE.md without committing -> must still raise
    (tmp_path / "FREEZE.md").write_text("# Freeze\n", encoding="utf-8")
    with pytest.raises(BlindingViolationError):
        assert_freeze_committed(tmp_path)

    # Commit FREEZE.md -> must pass
    subprocess.run(["git", "-C", str(tmp_path), "config", "user.email", "test@local"], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "config", "user.name", "Test"], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "add", "FREEZE.md"], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "commit", "-m", "freeze"], check=True, capture_output=True)
    assert_freeze_committed(tmp_path)

    # Modify FREEZE.md without committing -> must raise again
    (tmp_path / "FREEZE.md").write_text("# Modified\n", encoding="utf-8")
    with pytest.raises(BlindingViolationError):
        assert_freeze_committed(tmp_path)


def test_detectors_recover_probe_and_reject_contaminants() -> None:
    """Verify Model A and Model B recover a planted SGL probe and reject AGN, hot stars, and artifacts."""
    cone = [c for c in build_all_cones() if c.cone_id == "sirius__target"][0]
    det_a = KinematicSGLDetector(ModelAConfig())
    det_b = ThermalVetterDetector(ModelBConfig())

    probe = {
        "source_id": "PROBE_1",
        "pmra": cone.expected_pmra_arcsec_yr,
        "pmdec": cone.expected_pmdec_arcsec_yr,
        "sigpmra": 0.04,
        "sigpmdec": 0.04,
        "w1mpro_pm": 16.8,
        "w2mpro_pm": 14.8,
        "w1snr_pm": 8.0,
        "w2snr_pm": 25.0,
        "w2rchi2_pm": 1.1,
        "delon": 1.2,
        "delonsig": 0.15,
        "delonsnr": 8.0,
        "delat": 0.05,
        "delatsig": 0.15,
        "par_pm": 0.6,
        "par_pmsig": 0.1,
        "ab_flags": "00",
        "cc_flags": "0000",
        "w1sat": 0.0,
        "w2sat": 0.0,
        "nb": 1,
        "w2cov": 14.0,
    }
    assert det_a.score_record(probe, cone)["detected"] is True
    assert det_b.score_record(probe)["detected"] is True

    # Stationary red AGN -> rejected by BOTH Model A and Model B
    agn = {**probe, "pmra": 0.01, "pmdec": -0.01, "delon": 0.05, "delonsnr": 0.3, "par_pm": 0.02}
    assert det_a.score_record(agn, cone)["detected"] is False
    assert det_b.score_record(agn)["detected"] is False

    # Hot star (W1-W2 = 0.0) with high PM -> rejected by Model B
    hot_star = {**probe, "w1mpro_pm": 14.8, "w2mpro_pm": 14.8}
    assert det_b.score_record(hot_star)["detected"] is False

    # Artifact (ab_flags = "DD") -> rejected by BOTH Model A and Model B
    artifact = {**probe, "ab_flags": "DD"}
    assert det_a.score_record(artifact, cone)["detected"] is False
    assert det_b.score_record(artifact)["detected"] is False


def test_model_c_lima_and_poisson_upper_limit() -> None:
    """Verify exact Li & Ma (1983) zero-excess behavior and exact 95% CL zero-count bound -ln(0.05)."""
    res0 = PoissonExcessLimitModel.li_ma_excess(n_on=10, n_off=20, alpha=0.5)
    assert abs(res0["excess"]) < 1e-12
    assert abs(res0["two_delta_lnL"]) < 1e-12
    assert abs(res0["sigma_lima"]) < 1e-12

    res_sig = PoissonExcessLimitModel.li_ma_excess(n_on=15, n_off=2, alpha=0.5)
    assert res_sig["sigma_lima"] > 3.5
    assert res_sig["p_value_one_sided"] < 1e-3

    # Exact 95% CL upper bound for n_on = 0 is -ln(0.05) = 2.995732273553991
    mu95_zero = PoissonExcessLimitModel.poisson_upper_limit_95(n_on=0, expected_bg=1.2, cl=0.95)
    assert abs(mu95_zero - (-math.log(0.05))) < 1e-9

    # Monotonicity in n_on
    mu95_2 = PoissonExcessLimitModel.poisson_upper_limit_95(n_on=2, expected_bg=1.0, cl=0.95)
    assert mu95_2 > mu95_zero


def test_grief_par_pm_without_delon_consistency() -> None:
    """Regression test documenting the CatWISE2020 par_pm artifact found during vetting (GRIEF.md #1).

    In CatWISE2020, spurious deblended sources (e.g. 3427p530_b0-119678 and 2045p181_b0-049553)
    can exhibit par_pm / par_pmsig >= 5 while delonsnr < 2 or |delat| >> |delon|.
    Verify our diagnostic fields expose delonsnr and |delat|/|delon| so vetting rejects them.
    """
    cone = [c for c in build_all_cones() if c.cone_id == "luyten_726_8__target"][0]
    det_a = KinematicSGLDetector(ModelAConfig())
    spurious_blend = {
        "source_id": "2045p181_b0-049553",
        "pmra": 0.75246,
        "pmdec": -0.77069,
        "sigpmra": 0.0961,
        "sigpmdec": 0.0931,
        "w1mpro_pm": 17.684,
        "w2mpro_pm": 16.833,
        "w1snr_pm": 11.8,
        "w2snr_pm": 7.8,
        "rchi2_pm": 0.96,
        "delon": 0.858,
        "delonsig": 0.544,
        "delonsnr": 1.576,
        "delat": -3.332,
        "delatsig": 0.583,
        "par_pm": 2.203,
        "par_pmsig": 0.296,
        "ab_flags": "00",
        "nb": 1,
    }
    res = det_a.score_record(spurious_blend, cone)
    # Frozen pre-unblind detector flags it via par_snr, while diagnostic metrics expose the artifact:
    assert res["par_snr"] >= 5.0
    assert res["vec_match"] is False
    assert res["delonsnr"] < 2.0
    assert abs(spurious_blend["delat"]) / abs(spurious_blend["delon"]) > 3.0

