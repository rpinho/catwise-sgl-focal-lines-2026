"""End-to-end calibration (blinded) and unblinding pipeline for SGL focal-line search."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import math
from pathlib import Path
from typing import Dict, List, Sequence

from sgl_search.detectors import (
    KinematicSGLDetector,
    ModelAConfig,
    ModelBConfig,
    PoissonExcessLimitModel,
    ThermalVetterDetector,
)
from sgl_search.nulls import fit_empirical_noise_model, run_null_and_injection_swarm
from sgl_search.tap import assert_freeze_committed, fetch_cone
from sgl_search.targets import FocalLineCone, angular_separation_arcsec, build_all_cones


def fetch_cones_parallel(
    cones: Sequence[FocalLineCone],
    data_dir: Path,
    repo_root: Path,
    max_workers: int = 3,
    allow_network: bool = True,
) -> Dict[str, List[Dict[str, object]]]:
    """Fetch a set of CatWISE2020 cones with bounded concurrency (<=3 workers)."""
    out: Dict[str, List[Dict[str, object]]] = {}
    with ThreadPoolExecutor(max_workers=min(max_workers, 3)) as ex:
        futs = {
            ex.submit(fetch_cone, c, data_dir, repo_root, allow_network): c.cone_id
            for c in cones
        }
        for fut in as_completed(futs):
            cid = futs[fut]
            out[cid] = fut.result()
    return out


def _sanitize_hit(rec: Dict[str, object], cone: FocalLineCone) -> Dict[str, object]:
    """Compact JSON-safe summary of a candidate detection."""
    ra = float(rec.get("ra_pm", rec.get("ra", float("nan"))))  # type: ignore[arg-type]
    dec = float(rec.get("dec_pm", rec.get("dec", float("nan"))))  # type: ignore[arg-type]
    sep = angular_separation_arcsec(cone.ra_deg, cone.dec_deg, ra, dec) if (math.isfinite(ra) and math.isfinite(dec)) else float("nan")
    w1 = float(rec.get("w1mpro_pm", float("nan")))  # type: ignore[arg-type]
    w2 = float(rec.get("w2mpro_pm", float("nan")))  # type: ignore[arg-type]
    return {
        "source_id": str(rec.get("source_id", "")),
        "source_name": str(rec.get("source_name", "")),
        "cone_id": cone.cone_id,
        "ra_pm": round(ra, 6) if math.isfinite(ra) else None,
        "dec_pm": round(dec, 6) if math.isfinite(dec) else None,
        "sep_arcsec": round(sep, 2) if math.isfinite(sep) else None,
        "pmra": round(float(rec.get("pmra", float("nan"))), 4),  # type: ignore[arg-type]
        "pmdec": round(float(rec.get("pmdec", float("nan"))), 4),  # type: ignore[arg-type]
        "sigpmra": round(float(rec.get("sigpmra", float("nan"))), 4),  # type: ignore[arg-type]
        "sigpmdec": round(float(rec.get("sigpmdec", float("nan"))), 4),  # type: ignore[arg-type]
        "w1mpro_pm": round(w1, 3) if math.isfinite(w1) else None,
        "w2mpro_pm": round(w2, 3) if math.isfinite(w2) else None,
        "w1_minus_w2": round(w1 - w2, 3) if (math.isfinite(w1) and math.isfinite(w2)) else None,
        "w1snr_pm": round(float(rec.get("w1snr_pm", float("nan"))), 2) if math.isfinite(float(rec.get("w1snr_pm", float("nan")))) else None,  # type: ignore[arg-type]
        "w2snr_pm": round(float(rec.get("w2snr_pm", float("nan"))), 2) if math.isfinite(float(rec.get("w2snr_pm", float("nan")))) else None,  # type: ignore[arg-type]
        "delon": round(float(rec.get("delon", float("nan"))), 3) if math.isfinite(float(rec.get("delon", float("nan")))) else None,  # type: ignore[arg-type]
        "delonsnr": round(float(rec.get("delonsnr", float("nan"))), 2) if math.isfinite(float(rec.get("delonsnr", float("nan")))) else None,  # type: ignore[arg-type]
        "ab_flags": str(rec.get("ab_flags", "")),
        "cc_flags": str(rec.get("cc_flags", "")),
        "nb": int(rec.get("nb", -1)),  # type: ignore[arg-type]
    }


def run_calibration(repo_root: Path, data_dir: Path, out_path: Path, allow_network: bool = True) -> Dict[str, object]:
    """Run blinded calibration + >= 4,000-trial null/injection swarm strictly on off-line cones."""
    all_cones = build_all_cones()
    target_cones = [c for c in all_cones if c.kind == "target"]
    control_cones = [c for c in all_cones if c.kind != "target"]
    ctrl_data = fetch_cones_parallel(control_cones, data_dir, repo_root, allow_network=allow_network)

    swarm = run_null_and_injection_swarm(
        target_cones=target_cones,
        control_cones=control_cones,
        control_data=ctrl_data,
        cfg_a=ModelAConfig(),
        cfg_b=ModelBConfig(),
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(swarm, indent=2, sort_keys=True), encoding="utf-8")
    return swarm


def run_unblind(repo_root: Path, data_dir: Path, out_path: Path, allow_network: bool = True) -> Dict[str, object]:
    """Unblind the 11 on-line SGL focal-line target cones AFTER FREEZE.md is committed."""
    assert_freeze_committed(repo_root)

    all_cones = build_all_cones()
    target_cones = [c for c in all_cones if c.kind == "target"]
    control_cones = [c for c in all_cones if c.kind != "target"]

    ctrl_data = fetch_cones_parallel(control_cones, data_dir, repo_root, allow_network=allow_network)
    targ_data = fetch_cones_parallel(target_cones, data_dir, repo_root, allow_network=allow_network)

    det_a = KinematicSGLDetector(ModelAConfig())
    det_b = ThermalVetterDetector(ModelBConfig())

    # Fit empirical completeness from off-line controls + run deterministic injection curve
    all_ctrl_recs: List[Dict[str, object]] = []
    for c in control_cones:
        all_ctrl_recs.extend(ctrl_data[c.cone_id])
    noise = fit_empirical_noise_model(all_ctrl_recs)
    swarm = run_null_and_injection_swarm(
        target_cones=target_cones,
        control_cones=control_cones,
        control_data=ctrl_data,
        cfg_a=ModelAConfig(),
        cfg_b=ModelBConfig(),
    )

    def eval_group(cones: Sequence[FocalLineCone], data: Dict[str, List[Dict[str, object]]]) -> Dict[str, object]:
        per_cone = []
        hits_a_all, hits_b_all, hits_both_all = [], [], []
        tot_sources = 0
        for c in cones:
            recs = data[c.cone_id]
            tot_sources += len(recs)
            ha = det_a.run_cone(recs, c)
            hb = det_b.run_cone(recs)
            ids_a = {r["source_id"] for r in ha}
            ids_b = {r["source_id"] for r in hb}
            both_ids = ids_a & ids_b
            hboth = [r for r in hb if r["source_id"] in both_ids]
            hits_a_all.extend(_sanitize_hit(r, c) for r in ha)
            hits_b_all.extend(_sanitize_hit(r, c) for r in hb)
            hits_both_all.extend(_sanitize_hit(r, c) for r in hboth)
            per_cone.append({
                "cone_id": c.cone_id,
                "star_key": c.star_key,
                "glat_deg": round(c.glat_deg, 3),
                "n_sources": len(recs),
                "n_a": len(ha),
                "n_b": len(hb),
                "n_both": len(hboth),
            })
        return {
            "total_sources": tot_sources,
            "n_a": len(hits_a_all),
            "n_b": len(hits_b_all),
            "n_both": len(hits_both_all),
            "per_cone": per_cone,
            "hits_a": sorted(hits_a_all, key=lambda x: (x["cone_id"], x["source_id"])),
            "hits_b": sorted(hits_b_all, key=lambda x: (x["cone_id"], x["source_id"])),
            "hits_both": sorted(hits_both_all, key=lambda x: (x["cone_id"], x["source_id"])),
        }

    on_res = eval_group(target_cones, targ_data)
    off_res = eval_group(control_cones, ctrl_data)

    alpha_area = len(target_cones) / len(control_cones)
    alpha_crowd = on_res["total_sources"] / max(1, off_res["total_sources"])

    excess_stats = {}
    for ch in ("a", "b", "both"):
        n_on = int(on_res[f"n_{ch}"])
        n_off = int(off_res[f"n_{ch}"])
        excess_stats[ch] = {
            "equal_area": PoissonExcessLimitModel.li_ma_excess(n_on, n_off, alpha=alpha_area),
            "crowding_normalized": PoissonExcessLimitModel.li_ma_excess(n_on, n_off, alpha=alpha_crowd),
        }

    # Completeness-corrected 95% CL upper limits (using Model B + combined A&B recovery at W2 <= W2_90)
    comp_b = float(swarm["probe_injections"]["tpr_b_bright"])
    comp_both = float(swarm["probe_injections"]["tpr_both_bright"])
    limits_b = PoissonExcessLimitModel.compute_physical_upper_limits(
        w2_mag_90pct=noise.w2_completeness_90_mag,
        completeness_at_limit=max(comp_b, 1e-3),
        n_on=int(on_res["n_b"]),
        expected_bg=alpha_crowd * int(off_res["n_b"]),
        n_cones=len(target_cones),
    )
    limits_both = PoissonExcessLimitModel.compute_physical_upper_limits(
        w2_mag_90pct=noise.w2_completeness_90_mag,
        completeness_at_limit=max(comp_both, 1e-3),
        n_on=int(on_res["n_both"]),
        expected_bg=alpha_crowd * int(off_res["n_both"]),
        n_cones=len(target_cones),
    )

    payload = {
        "n_target_cones": len(target_cones),
        "n_control_cones": len(control_cones),
        "alpha_area": alpha_area,
        "alpha_crowd": alpha_crowd,
        "w2_completeness_90_mag": noise.w2_completeness_90_mag,
        "calibration_swarm": swarm,
        "on_line": on_res,
        "off_line": off_res,
        "model_c_excess": excess_stats,
        "model_c_limits_model_b": limits_b,
        "model_c_limits_combined_ab": limits_both,
    }
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    payload["sha256_canonical"] = hashlib.sha256(canonical.encode("utf-8")).hexdigest()

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description="SGL Focal-Line CatWISE2020 Pipeline")
    parser.add_argument("--mode", choices=["calibrate", "unblind"], required=True)
    parser.add_argument("--repo-root", type=Path, default=Path("."))
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--offline", action="store_true", help="Disallow network; read cache only")
    args = parser.parse_args()

    out = args.out or (
        args.repo_root / "results" / ("calibration_pre_freeze.json" if args.mode == "calibrate" else "unblind_results.json")
    )
    if args.mode == "calibrate":
        res = run_calibration(args.repo_root, args.data_dir, out, allow_network=not args.offline)
        print(json.dumps({
            "total_trials": res["total_trials"],
            "w2_completeness_90_mag": res["w2_completeness_90_mag"],
            "probe_injections": {k: v for k, v in res["probe_injections"].items() if k != "completeness_curve"},
            "contaminant_controls": res["contaminant_controls"],
            "offline_control_baseline": res["offline_control_baseline"],
            "split_half_nulls": res["split_half_nulls"],
            "pm_scramble_nulls": res["pm_scramble_nulls"],
        }, indent=2))
    else:
        res = run_unblind(args.repo_root, args.data_dir, out, allow_network=not args.offline)
        print(json.dumps({
            "sha256_canonical": res["sha256_canonical"],
            "n_on_sources": res["on_line"]["total_sources"],
            "n_off_sources": res["off_line"]["total_sources"],
            "on_counts": {k: res["on_line"][k] for k in ("n_a", "n_b", "n_both")},
            "off_counts": {k: res["off_line"][k] for k in ("n_a", "n_b", "n_both")},
            "model_c_excess": res["model_c_excess"],
            "limits_combined_ab_rate95": res["model_c_limits_combined_ab"]["rate_per_focal_line_95"],
        }, indent=2))


if __name__ == "__main__":
    main()
