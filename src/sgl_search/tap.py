"""IRSA TAP client for CatWISE2020 with hard pre-freeze blinding guard."""

from __future__ import annotations

import csv
import io
from pathlib import Path
import subprocess
import time
from typing import Dict, List, Optional
import requests

from sgl_search.targets import FocalLineCone

IRSA_TAP_SYNC_URL = "https://irsa.ipac.caltech.edu/TAP/sync"

CATWISE_COLUMNS = [
    "source_id", "source_name",
    "ra", "dec", "ra_pm", "dec_pm", "sigra_pm", "sigdec_pm",
    "pmra", "pmdec", "sigpmra", "sigpmdec",
    "w1mpro_pm", "w1sigmpro_pm", "w1snr_pm",
    "w2mpro_pm", "w2sigmpro_pm", "w2snr_pm",
    "w1rchi2_pm", "w2rchi2_pm", "rchi2_pm",
    "pmcode", "dist_ad", "dw1mag", "dw2mag",
    "delon", "delonsig", "delonsnr", "delat", "delatsig", "delatsnr",
    "par_pm", "par_pmsig", "par_stat", "par_sigma",
    "ab_flags", "cc_flags", "w1sat", "w2sat", "nb", "na",
    "w1cov", "w2cov", "elon", "elat", "glon", "glat", "meanobsmjd",
]

FLOAT_COLS = {
    "ra", "dec", "ra_pm", "dec_pm", "sigra_pm", "sigdec_pm",
    "pmra", "pmdec", "sigpmra", "sigpmdec",
    "w1mpro_pm", "w1sigmpro_pm", "w1snr_pm",
    "w2mpro_pm", "w2sigmpro_pm", "w2snr_pm",
    "w1rchi2_pm", "w2rchi2_pm", "rchi2_pm",
    "dist_ad", "dw1mag", "dw2mag",
    "delon", "delonsig", "delonsnr", "delat", "delatsig", "delatsnr",
    "par_pm", "par_pmsig", "par_stat", "par_sigma",
    "w1sat", "w2sat", "w1cov", "w2cov", "elon", "elat", "glon", "glat", "meanobsmjd",
}
INT_COLS = {"nb", "na"}


class BlindingViolationError(RuntimeError):
    """Raised if code attempts to fetch or score on-line target cones before FREEZE.md is committed."""


def assert_freeze_committed(repo_root: Path) -> None:
    """Hard blinding guard: verify FREEZE.md exists and is cleanly committed in git."""
    freeze_path = repo_root / "FREEZE.md"
    if not freeze_path.is_file():
        raise BlindingViolationError(
            f"BLINDING GUARD: {freeze_path} does not exist. Cannot unblind target cones."
        )
    tracked = subprocess.run(
        ["git", "-C", str(repo_root), "ls-files", "--error-unmatch", "FREEZE.md"],
        capture_output=True, text=True, check=False,
    )
    if tracked.returncode != 0:
        raise BlindingViolationError(
            "BLINDING GUARD: FREEZE.md is not committed in git. Commit FREEZE.md before unblinding."
        )
    status = subprocess.run(
        ["git", "-C", str(repo_root), "status", "--porcelain", "FREEZE.md"],
        capture_output=True, text=True, check=False,
    )
    if status.stdout.strip():
        raise BlindingViolationError(
            f"BLINDING GUARD: FREEZE.md has uncommitted changes ({status.stdout.strip()}). Commit before unblinding."
        )


def build_adql_cone_query(ra_deg: float, dec_deg: float, radius_arcsec: float) -> str:
    """Construct exact ADQL cone-search query for CatWISE2020."""
    radius_deg = radius_arcsec / 3600.0
    cols = ", ".join(CATWISE_COLUMNS)
    return (
        f"SELECT {cols} FROM catwise_2020 "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), "
        f"CIRCLE('ICRS', {ra_deg:.7f}, {dec_deg:.7f}, {radius_deg:.7f})) = 1"
    )


def parse_catwise_csv(csv_text: str) -> List[Dict[str, object]]:
    """Parse CatWISE2020 CSV response into typed records."""
    rows: List[Dict[str, object]] = []
    reader = csv.DictReader(io.StringIO(csv_text))
    for raw in reader:
        rec: Dict[str, object] = {}
        for k, v in raw.items():
            if k is None:
                continue
            val = (v or "").strip()
            if k in FLOAT_COLS:
                if val == "" or val.lower() == "null" or val.lower() == "nan":
                    rec[k] = float("nan")
                else:
                    rec[k] = float(val)
            elif k in INT_COLS:
                rec[k] = int(val) if val and val.lower() != "null" else -1
            else:
                rec[k] = val
        rows.append(rec)
    return rows


def fetch_cone(
    cone: FocalLineCone,
    data_dir: Path,
    repo_root: Path,
    allow_network: bool = True,
    max_retries: int = 3,
) -> List[Dict[str, object]]:
    """Fetch a single CatWISE2020 cone (with disk cache and hard blinding guard)."""
    if cone.kind == "target":
        assert_freeze_committed(repo_root)
        subdir = data_dir / "target"
    else:
        subdir = data_dir / "control"
    subdir.mkdir(parents=True, exist_ok=True)
    cache_path = subdir / f"{cone.cone_id}.csv"

    if cache_path.is_file():
        return parse_catwise_csv(cache_path.read_text(encoding="utf-8"))

    if not allow_network:
        raise FileNotFoundError(f"Cached cone not found and network disabled: {cache_path}")

    query = build_adql_cone_query(cone.ra_deg, cone.dec_deg, cone.radius_arcsec)
    last_err: Optional[Exception] = None
    for attempt in range(1, max_retries + 1):
        try:
            resp = requests.post(
                IRSA_TAP_SYNC_URL,
                data={"QUERY": query, "FORMAT": "csv"},
                timeout=60,
            )
            if resp.status_code == 200 and resp.text.startswith("source_id,"):
                cache_path.write_text(resp.text, encoding="utf-8")
                return parse_catwise_csv(resp.text)
            last_err = RuntimeError(f"IRSA TAP HTTP {resp.status_code}: {resp.text[:300]}")
        except Exception as exc:
            last_err = exc
        time.sleep(1.5 * attempt)

    raise RuntimeError(f"Failed to fetch {cone.cone_id} after {max_retries} attempts: {last_err}")
