# REFEREE_R1.md — Independent Blind CLEAN_ROOM Referee Report

**Target Lane:** `alien_sgl_focal_lines` (Lead #14)  
**Audited Commit:** `1803582118b6c6c9a776ed16a1017ebe2396bc53` (`HEAD`)  
**Pre-Freeze Commit:** `c747a7b9fc4464ce7a9ca149896b8e4e47f967e5`  
**Standard:** `SWARM_IT_RULES.md` (CLEAN_ROOM blind audit standard)  
**Verdict:** **`VERDICT: ACCEPT`**

---

## Executive Summary

An independent, adversarial CLEAN_ROOM audit was performed on `alien_sgl_focal_lines` (`HEAD = 18035821`). All four checklist items pass with exact numerical agreement:

1. **Pre-registration & blinding order** is forensically verified via git commit history, file modification timestamps, and code-level blinding enforcement.
2. **Fresh-clone offline rerun** reproduces `results/unblind_results.json` **byte-for-byte** (`sha256_canonical = d0fea27a0f2802c184cc2ba4f742ae25a4443b2b926fdd58be31a221c91b850b`) in `5.49 s`, and `PYTHONPATH=src .venv/bin/pytest -v` passes **8/8** tests.
3. **Antipodal geometry, CatWISE2020 artifact/smearing disclosures, Li & Ma statistics, and 95% CL occupancy/luminosity/radius bounds** are independently verified to machine precision.
4. **Both raw on-line `Model A ∩ B` candidates** (`3427p530_b0-119678`, `2045p181_b0-049553`) are independently confirmed from the raw CatWISE2020 CSVs to be unambiguous deblending / `par_pm` artifacts.

Four minor, non-blocking engineering/provenance notes are logged in Section 5; none affect any scientific conclusion or numerical bound.

---

## 1. Pre-Registration & Blinding Audit

- **Git ordering:**
  - `c747a7b9` (`2026-12-13 13:13:38 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, all 7 files in `src/sgl_search/`, `results/calibration_pre_freeze.json`, and 7 regression tests in `tests/test_sgl_search.py`.
  - `18035821` (`2026-12-13 13:22:11 -0500`) committed only `GRIEF.md`, `STATUS.md`, `results/unblind_results.json`, and 1 post-unblind regression test (`tests/test_sgl_search.py:206-241`). **Zero lines were modified in `src/` or `FREEZE.md` between pre-freeze and unblinding.**
- **Data cache timestamps:**
  - All 22 off-line control cones in `data/control/*.csv` have modification timestamps `13:02–13:11` (before `c747a7b9`).
  - All 11 on-line target cones in `data/target/*.csv` have modification timestamps `13:14–13:19` (strictly after `c747a7b9` and before `18035821`).
- **Hard blinding guard:** `src/sgl_search/tap.py:49-71` (`assert_freeze_committed`) blocks any `kind == "target"` query (`src/sgl_search/tap.py:116-117`) and `run_unblind()` (`src/sgl_search/pipeline.py:97`) unless `FREEZE.md` exists, is tracked in git, and has zero uncommitted modifications. Verified by `tests/test_sgl_search.py:113-134`.
- **Pre-freeze vs unblind calibration consistency:** `results/calibration_pre_freeze.json` is byte-for-byte identical to `results/unblind_results.json["calibration_swarm"]` (`True`).

---

## 2. Clean-Room Verification (`pytest` & Fresh-Clone Rerun)

- **Test suite:**
  - `PYTHONPATH=src .venv/bin/pytest -v`: **8 passed in 2.09 s** (see Note 5.1 regarding `PYTHONPATH=src`).
- **Fresh-clone offline rerun:**
  - Cloned the repository to a clean temporary directory, copied `data/`, and executed:
    `env PYTHONPATH=src .venv/bin/python -m sgl_search.pipeline --mode unblind --offline --out results/unblind_rerun.json`
  - `diff -u results/unblind_results.json results/unblind_rerun.json`: **empty (`EXACT_BYTE_MATCH`)**.
  - Canonical SHA-256: `d0fea27a0f2802c184cc2ba4f742ae25a4443b2b926fdd58be31a221c91b850b`.
  - Wall time: `5.49 s` (`4.74 s` user, `0.73 s` sys).
  - Memory (`/usr/bin/time -l`): `413.3 MB` peak memory footprint (`440.7 MB` max RSS; see Note 5.3).

---

## 3. Critical Scientific & Mathematical Audit

### 3(a). Antipode Sky Coordinates & Proper-Motion Sign-Law Geometry
Independently recomputed geodesic propagation from J2000.0 to MJD 57170.0 (`J2015.405`, $\Delta t = 15.405\text{ yr}$, `src/sgl_search/targets.py:15-17,224-266`) and numerical finite-difference proper motions for all 11 cones (`NEAREST_10_SYSTEMS`, `src/sgl_search/targets.py:69-191`):
- **Antipode exactness:** $\hat{u}_S \cdot \hat{u}_A = -1.000000000000$ (`0.00"` position discrepancy across all 11 systems).
- **Proper-motion sign law:** $(\mu_{\alpha^*, A}, \mu_{\delta, A}) = (+\mu_{\alpha^*, S}, -\mu_{\delta, S})$ holds via tangent-basis parity $\hat{e}_\alpha(\alpha+\pi, -\delta) = -\hat{e}_\alpha(\alpha, \delta)$ and $\hat{e}_\delta(\alpha+\pi, -\delta) = +\hat{e}_\delta(\alpha, \delta)$ (`ASSUMPTIONS.md:7-10`). Independent finite-difference projection matches `compute_antipode()` to $\le 3.1 \times 10^{-7}\,''/\text{yr}$, with geodesic curvature over 15.405 yr $\le 0.0021\,''/\text{yr}$ (largest for Proxima Cen).
- **Cone independence:** All 33 cones (11 target + 22 control) are strictly disjoint; minimum pairwise center separation is `2.1856°` (`proxima_cen__target` vs `alpha_cen_ab__target`), well above $2 R_{\text{cone}} = 0.250^\circ$.

### 3(b). CatWISE2020 Artifact Handling (`par_pm` Bug & Coadd Smearing Disclosure)
- **`par_pm` bug (`src/sgl_search/detectors.py:180-181`):** Channel A2 triggers `ecl_parallax_ok = True` whenever `par_pm / par_pmsig >= 5.0` without enforcing `delonsnr >= 5.0` or `|delat|/|delon| <= 0.75`. Forensic channel decomposition on the cached CSVs shows:
  - On-line Model A (`14` hits): `7` `vec_match`, `0` `delon_ok`, `7` `par_pm_ONLY` (including both `Model A ∩ B` hits).
  - Off-line Model A (`33` hits): `8` `vec_match`, `18` `delon_ok`, `7` `par_pm_ONLY`.
  - **Disposition check:** The author correctly did *not* mutate the frozen detector post-unblinding, transparently reported both pre-vetting (`n_on = 2`) and post-vetting (`n_on = 0`) bounds, documented the root cause in `GRIEF.md:7-10`, and added `tests/test_sgl_search.py:206-241`.
- **Coadd smearing & quadrature parallax splitting:** `ASSUMPTIONS.md:24-29` and `GRIEF.md:12-18,24-26` honestly and quantitatively disclose that:
  1. 8/11 focal lines have $\mu_S = 2.79\text{--}10.39''/\text{yr}$ ($22''\text{--}83''$ over 8 yr), causing full-depth unWISE coadd smearing for fast-tracking probes; the CatWISE2020 limits strictly cover $\mu \lesssim 2''/\text{yr}$ (Sirius, Ross 154, Ross 248, or slow-drifting relays).
  2. Quadrature parallax splitting ($2\varpi = 6.9'\text{--}12.5'$) imposes a $+0.38\text{--}0.75\text{ mag}$ effective depth penalty ($\times 1.41$ in $R_{\text{eff}}$, $\times 2.00$ in $L_{\text{th}}$ at $+0.75\text{ mag}$).
  3. The search constrains terawatt-class, km-scale thermal emitters, not small robotic probes.

### 3(c). Li & Ma Excess & 95% CL Occupancy / Luminosity / Radius Bounds
Independently verified against `src/sgl_search/detectors.py:283-383`, `src/sgl_search/physics.py:30-88`, and `results/unblind_results.json`:
- **Counts & exposure ratios:** `N_on = 28,818`, `N_off = 56,228` $\Rightarrow$ $\alpha_{\text{area}} = 0.5000$, $\alpha_{\text{crowd}} = 28818 / 56228 = 0.5125204524$.
- **Primary channel (`Model A ∩ B`, `2` on vs `0` off):**
  - Crowding-normalized: exact one-sided binomial $p = [\alpha_{\text{crowd}} / (1 + \alpha_{\text{crowd}})]^2 = 0.1148206206$ (`0.1148`), $\sigma_{\text{LiMa}} = \sqrt{4 \ln((1 + \alpha_{\text{crowd}})/\alpha_{\text{crowd}})} = +2.0806$.
  - Equal-area: $p = (1/3)^2 = 0.1111111111$, $\sigma_{\text{LiMa}} = \sqrt{4\ln 3} = +2.0963$.
  - Both lie far short of the pre-registered $p < 0.001$ threshold (`FREEZE.md:52`).
- **Secondary channels (crowding-normalized):**
  - Model A: `14` on vs `33` off (`expected = 16.91`, $\sigma_{\text{LiMa}} = -0.600$, $p = 0.770$).
  - Model B: `21` on vs `30` off (`expected = 15.38`, $\sigma_{\text{LiMa}} = +1.084$, $p = 0.170$).
- **95% CL occupancy bounds ($C = 2278 / 2305 = 0.988286$, $N_{\text{cones}} = 11$):**
  - Pre-vetting (`n_on = 2`, `b = 0`): $\mu_{95} = \tfrac{1}{2}\chi^2_{6; 0.95} = 6.295794 \Rightarrow \lambda_{95} \le 0.579129$ / focal line (`<= 0.579`).
  - Post-vetting (`n_on = 0`): $\mu_{95} = -\ln(0.05) = 2.995732 \Rightarrow \lambda_{95} \le 0.275567$ / focal line (`<= 0.276`).
- **95% CL physical blackbody bounds ($W2_{90} = 16.60\text{ mag}$, $\varepsilon = 1$, nominal):**
  - Independently recomputed from CODATA constants and Jarrett et al. (2011) zero point (`W2_F0_JY = 171.787`, `W2_LAMBDA_M = 4.6028e-6`):
    - $d = 550\text{ AU}$: `300 K` $\to (83.515\text{ km}, 40.256\text{ TW})$; `500 K` $\to (10.383\text{ km}, 4.801\text{ TW})$; **`800 K` $\to (3.186\text{ km}, 2.963\text{ TW})$**; `1200 K` $\to (1.615\text{ km}, 3.854\text{ TW})$.
    - $d = 1000\text{ AU}$: `300 K` $\to (151.845\text{ km}, 133.079\text{ TW})$; `500 K` $\to (18.878\text{ km}, 15.871\text{ TW})$; **`800 K` $\to (5.793\text{ km}, 9.794\text{ TW})$**; `1200 K` $\to (2.936\text{ km}, 12.739\text{ TW})$.
  - All 8 grid points match `results/unblind_results.json` and `STATUS.md:40-41` to every quoted digit.

### 3(d). Independent Vetting of the 2 Raw On-Line Candidates
Directly inspected `data/target/luhman_16__target.csv` and `data/target/luyten_726_8__target.csv`:

1. **`3427p530_b0-119678` (`J224833.56+531837.2`, `luhman_16__target`, $b = -5.29^\circ$):**
   - `W1 = 17.579`, `W2 = 16.868` ($W1 - W2 = 0.711$, fainter than $W2_{90} = 16.60$).
   - `delon = -0.045 ± 0.517"` (`delonsnr = 0.087`), `delat = 0.0"`, `par_stat = 0.009 ± 0.254"` ($0.04\sigma$), yet `par_pm = 2.076 ± 0.344"` ($6.03\sigma$) with `pmcode = 3N001`.
   - PM `(+0.629, +0.412) "/yr` is **anti-aligned** with Luhman 16's antipodal PM `(-2.767, -0.358) "/yr` ($\cos\Delta\phi = -0.900$).
   - Sits in a crowded region (7 CatWISE2020 sources within `15"`), `4.76"` from opposite-RA-PM recoil neighbor `3427p530_b0-176747` (`pm = (-0.517, +0.376)`) and `4.96"` from `1.85 mag` brighter star `3427p530_b0-062541` (`W1 = 15.73`). **Confirmed Galactic-plane deblending artifact.**
2. **`2045p181_b0-049553` (`J133904.27+175724.3`, `luyten_726_8__target`, $b = +75.69^\circ$):**
   - `W1 = 17.684`, `W2 = 16.833` ($W1 - W2 = 0.851$, fainter than $W2_{90} = 16.60$).
   - `delon = +0.858 ± 0.544"` (`delonsnr = 1.576`), dwarfed by an unphysical `delat = -3.332 ± 0.583"` (`delatsnr = 5.713`, $|\text{delat}|/|\text{delon}| = 3.88$), yet `par_pm = 2.203 ± 0.296"` ($7.44\sigma$) with `pmcode = 2N000`.
   - PM `(+0.752, -0.771) "/yr` fails both alignment ($\cos\Delta\phi = 0.810 < 0.85$) and magnitude ratio (`0.323 < 0.50`) against Luyten 726-8's antipodal PM `(+3.282, -0.564) "/yr`.
   - Sits `9.40"` from brighter stationary neighbor `2045p181_b0-006611` (`W1 = 16.15`, `W2 = 16.31`). **Confirmed spurious `par_pm` blend.**

---

## 4. Minor Non-Blocking Notes (Informational)

1. **Test runner packaging:** There is no `pyproject.toml` or `pytest.ini` setting `pythonpath = ["src"]`, so bare `.venv/bin/pytest` fails with `ModuleNotFoundError: No module named 'sgl_search'` unless invoked with `PYTHONPATH=src`.
2. **External cross-match provenance:** `STATUS.md:34` and `GRIEF.md:8` cite external cross-match values for `2045p181_b0-049553` (`AllWISE J133904.21+175725.2`, `W2-W3 = +4.28`, `Gaia G = 17.49`) that are not archived in `data/` or scripted in `src/`. Because internal CatWISE2020 diagnostics (`delat = -3.33 ± 0.58"`, `delonsnr = 1.58`, `pmcode = 2N000`, `9.40"` neighbor) independently falsify the candidate, this is non-blocking.
3. **Peak RAM:** Clean-room offline rerun used `413.3 MB` peak memory footprint (`440.7 MB` max RSS), slightly above the `0.3 GB` checklist guideline, due to holding all 85,046 parsed CatWISE2020 Python dicts in memory simultaneously.
4. **Empirical $W2_{90}$ calibration:** The histogram-peak proxy (`16.90 - 0.30 = 16.60 mag`, `src/sgl_search/nulls.py:84-88`) is ~`0.13 mag` deeper than Marocco et al. (2021)'s all-sky 90% W2 completeness (~`16.47 mag`), which is minor relative to the explicitly disclosed `+0.75 mag` quadrature-splitting penalty (`GRIEF.md:16-18`).

---

## Final Verdict

**`VERDICT: ACCEPT`**

The pre-registration protocol, blinding boundary, fresh-clone reproducibility, astrometric geometry, statistical inference, physical bounds, and adversarial self-critique (`ASSUMPTIONS.md`, `GRIEF.md`) all meet the CLEAN_ROOM bar under `SWARM_IT_RULES.md`.
