# FREEZE.md — Pre-Registration Protocol (Committed Before Unblinding)

**Lane:** `alien_sgl_focal_lines` (Lead #14)  
**Blinding Status at Commit:** ZERO on-line target cones queried or inspected. All calibration performed strictly on 22 matched off-line control cones (`56,228` CatWISE2020 sources) and `5,000` synthetic/null trials (`results/calibration_pre_freeze.json`).  
**Enforcement:** `sgl_search.tap.assert_freeze_committed()` blocks any TAP query or analysis of `kind == "target"` cones unless `FREEZE.md` is cleanly committed in git.

---

## 1. Frozen Target Set (10 Nearest Stellar Systems -> 11 SGL Focal-Line Cones)
Each star's ICRS J2000 position and proper motion (CDS/SIMBAD: Gaia DR3 / Hipparcos / Lazorenko+2018 / Kirkpatrick+2021) is propagated geodesically to CatWISE2020 reference epoch **MJD 57170.0 (J2015.405)** before taking the exact antipode $\hat{u}_A = -\hat{u}_S$, $\dot{\hat{u}}_A = -\dot{\hat{u}}_S$.

- Cone radius: **$R_{\text{cone}} = 450.0''$ ($7.5'$, $0.125^\circ$)** (enclosing the $206.3''$–$375.0''$ quadrature parallax envelope for $d \in [550, 1000]\text{ AU}$ plus SSB reflex $\le 3.8''$ and focal-line offsets).
- Matched off-line control cones: **22 cones** at $(\lambda_A - 15^\circ, \beta_A)$ and $(\lambda_A + 15^\circ, \beta_A)$ (identical ecliptic latitude $\beta_A$).
- Target systems: Proxima Cen, Alpha Cen AB (split from Proxima due to $2.18^\circ$ separation), Barnard's Star, Luhman 16 AB, WISE 0855-0714, Wolf 359, Lalande 21185, Sirius AB, Luyten 726-8 (BL/UV Cet), Ross 154, Ross 248.

## 2. Frozen Detector Configurations (3 Independent Models)

### Model A — `KinematicSGLDetector` (Astrometric/Kinematic, Zero Color Information)
- `min_pm_snr = 7.0`, `min_pm_arcsec_yr = 0.25`, `max_sigpm_arcsec_yr = 0.20`
- `min_band_snr = 5.0`, `max_rchi2_pm = 3.0`, `max_nb = 1`, `require_clean_ab = True` (`ab_flags in ("00", "")`)
- **Channel A1 (Matched Antipodal PM Vector):** $\cos\Delta\phi \ge 0.85$ and $0.50 \le \mu / \mu_A \le 2.00$
- **Channel A2 (Ecliptic Parallax Consistency):** `delonsnr >= 5.0` with `|delat|/|delon| <= 0.75`, OR `par_pm / par_pmsig >= 5.0`

### Model B — `ThermalVetterDetector` (Mid-IR Blackbody Color + Artifact Vetter)
- `min_w2_snr = 5.0`, `min_w1_minus_w2 = 0.70` ($T \lesssim 1200\text{ K}$) OR W1-dropout (`w1snr_pm < 3.0`, $T \lesssim 350\text{ K}$)
- `min_pm_snr = 7.0`, `min_pm_arcsec_yr = 0.25`, `max_sigpm_arcsec_yr = 0.20`
- Artifact vetter: `ab_flags in ("00", "")`, `cc_flags in ("0000", "")`, `w1sat < 0.05`, `w2sat < 0.05`, `w2cov >= 6.0`, `w2rchi2_pm <= 3.0`, `nb <= 1`

### Model C — `PoissonExcessLimitModel` (Population Excess + 95% CL Physical Limits)
- Exact Li & Ma (1983) likelihood ratio $2\Delta\ln\mathcal{L}$ and exact one-sided binomial $p$-value under BOTH equal-area ($\alpha_{\text{area}} = 11/22 = 0.5$) and crowding-normalized ($\alpha_{\text{crowd}} = N_{\text{tot,on}} / N_{\text{tot,off}}$) nulls.
- Exact truncated-Poisson 95% CL upper limits on occupancy per focal line ($\mu_{95} / (11 \cdot C)$) and blackbody $(R_{\text{eff}}, L_{\text{th}})$ at $d \in \{550, 1000\}\text{ AU}$, $T \in \{300, 500, 800, 1200\}\text{ K}$ evaluated at empirical $W2_{90} = 16.60\text{ mag}$.

## 3. Pre-Freeze Calibration & 5,000-Trial Null/Injection Verification
From `results/calibration_pre_freeze.json` (seed `20261213`):
- **Total trials:** `5,000` (`2,500` synthetic probes + `500` synthetic contaminants + `1,000` split-half off-line nulls + `1,000` PM-angle-scrambled nulls).
- **Empirical $W2_{90}$ limit (off-line controls):** `16.60 mag`.
- **Synthetic SGL probe recovery ($W2 \le 16.60$, $n = 2,305$):**
  - Model A: `100.00%`
  - Model B: `98.83%`
  - **Model A $\cap$ B (Primary):** **`98.83%`**
- **Synthetic contaminant rejection ($n = 500$):**
  - AGN ($n=166$): FPR A=`0.0%`, B=`0.0%`, A$\cap$B=`0.0%`
  - Hot stars ($n=166$): FPR A=`1.20%`, B=`0.0%`, A$\cap$B=`0.0%`
  - Artifacts ($n=168$): FPR A=`0.0%`, B=`0.0%`, A$\cap$B=`0.0%`
- **Real off-line control baseline (`22` cones, `56,228` sources):**
  - Model A alone: `33` hits (per-source FPR `5.87e-4`; split-half `FAR(p<0.01) = 0.321` due to Galactic-plane crowding overdispersion — **demoted to secondary diagnostic**)
  - Model B alone: `30` hits (per-source FPR `5.34e-4`; split-half `FAR(p<0.01) = 0.050` — **secondary**)
  - **Model A $\cap$ B (Primary):** **`0` hits out of `56,228` sources** (per-source FPR `< 1.8e-5`; split-half `FAR(p<0.01) = 0.000`!)

## 4. Pre-Registered Decision Rule
- **Primary Discovery Channel:** Model A $\cap$ Model B. Any candidate surviving Model A $\cap$ B is inspected individually against known astronomical catalogs (brown dwarfs / M-dwarfs / blends).
- **Population Excess Criterion:** Crowding-normalized Model C Li & Ma one-sided $p < 0.001$ ($\sigma_{\text{LiMa}} \ge 3.1$) in Model A $\cap$ B or Model B.
- **Null Result Rule:** If no unexplained candidate survives Model A $\cap$ B and no population excess crosses $p < 0.001$, report a clean null result with exact completeness-corrected 95% CL upper limits on probe occupancy, $L_{\text{th}}(T, d)$, and $R_{\text{eff}}(T, d)$ at 550–1,000 AU.
