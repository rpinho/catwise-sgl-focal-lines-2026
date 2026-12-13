# STATUS.md — `alien_sgl_focal_lines` (Lead #14)

**Last updated (UTC):** 2026-12-13T18:24:00Z  
**Status:** COMPLETE — Pre-freeze committed (`c747a7b`), unblinded cleanly, both pre-vetting candidates falsified as blends/artifacts, null result + 95% CL upper limits established, `ASSUMPTIONS.md` & `GRIEF.md` written, `pytest` (8/8) passing.

---

## 1. Dataset & Experimental Design
- **Catalog:** Real public **CatWISE2020** via IRSA TAP (`catwise_2020`, MJD 57170.0 = J2015.405).
- **Target cones:** **11 SGL focal-line cones** ($R = 450'' = 7.5'$) directly antipodal to the **10 nearest stellar systems** (Proxima Cen, Alpha Cen AB, Barnard's Star, Luhman 16 AB, WISE 0855-0714, Wolf 359, Lalande 21185, Sirius AB, Luyten 726-8, Ross 154, Ross 248), geodesically propagated from J2000 to J2015.405 with exact antipodal proper-motion sign law $(\mu_{\alpha^*, A} = +\mu_{\alpha^*, S}, \mu_{\delta, A} = -\mu_{\delta, S})$.
  - Total on-line sources: **`28,818`**
- **Control cones:** **22 matched off-line cones** at $\pm 15^\circ$ ecliptic longitude and identical ecliptic latitude $\beta_A$.
  - Total off-line sources: **`56,228`** ($\alpha_{\text{area}} = 0.5000$, $\alpha_{\text{crowd}} = 0.5125$).
- **Pre-freeze commit:** `c747a7b9fc4464ce7a9ca149896b8e4e47f967e5` (hard-enforced in code by `sgl_search.tap.assert_freeze_committed()`).

## 2. Pre-Freeze Calibration & 5,000-Trial Null/Injection Swarm
- **Trials:** `5,000` (`2,500` synthetic probes + `500` contaminants + `1,000` split-half off-line nulls + `1,000` PM-angle-scrambled nulls).
- **Empirical $W2_{90}$ completeness limit:** `16.60 mag`.
- **Synthetic SGL probe recovery ($W2 \le 16.60$, $n = 2,305$):**
  - Model A: `100.00%`, Model B: `98.83%`, **Model A $\cap$ B (Primary): `98.83%`**.
- **Synthetic contaminant FPR ($n = 500$):** `0.00%` in Model A $\cap$ B across AGN (`0/166`), hot stars (`0/166`), and artifacts (`0/168`).
- **Real off-line baseline (`22` cones, `56,228` sources):**
  - Model A: `33` hits (`FAR(p<0.01) = 0.321` due to Galactic-plane crowding — demoted pre-freeze).
  - Model B: `30` hits (`FAR(p<0.01) = 0.050`).
  - **Model A $\cap$ B (Primary): `0 / 56,228` hits** (per-source FPR $< 1.8 \times 10^{-5}$, split-half `FAR(p<0.01) = 0.000`).

## 3. Unblinded Results (`results/unblind_results.json`)
- **Canonical SHA-256:** `d0fea27a0f2802c184cc2ba4f742ae25a4443b2b926fdd58be31a221c91b850b`
- **Model A (Kinematic):** `14` on-line vs `33` off-line (crowding-normalized expected `16.91`, $\sigma_{\text{LiMa}} = -0.60$, one-sided $p = 0.770$).
- **Model B (Thermal + Artifact Vetter):** `21` on-line vs `30` off-line (crowding-normalized expected `15.38`, $\sigma_{\text{LiMa}} = +1.08$, one-sided $p = 0.170$).
- **Model A $\cap$ B (Primary):** `2` on-line vs `0` off-line ($\sigma_{\text{LiMa}} = +2.08$, exact one-sided $p = 0.1148$, below pre-registered $p < 0.001$).
  - **Individual vetting falsified both candidates:**
    1. `3427p530_b0-119678` (`luhman_16__target`): `4.96"` from a 1.85-mag brighter star (`3427p530_b0-062541`), `4.76"` from opposite-PM recoil companion (`3427p530_b0-176747`), `delon = -0.045"` (`0.09σ`, zero parallax), anti-aligned PM (`cos = -0.90`). Confirmed Galactic-plane deblending artifact.
    2. `2045p181_b0-049553` (`luyten_726_8__target`): AllWISE `J133904.21+175725.2` (`W2-W3 = +4.28` extragalactic galaxy/AGN), `9.40"` from bright Gaia star (`G = 17.49`), physically impossible `5.7σ` ecliptic-latitude jump (`delat = -3.33 ± 0.58"`, `delonsnr = 1.58`). Confirmed spurious `par_pm` blend.
- **Post-vetting surviving SGL probe candidates:** **`0`**.

## 4. Completeness-Corrected 95% CL Upper Limits (Model C, $W2_{90} = 16.60\text{ mag}$, $C = 98.83\%$)
- **Focal-line occupancy:** $\lambda_{95} \le 0.579$ / focal line (pre-vetting `n_on = 2`), **$\lambda_{95} \le 0.276$ / focal line** (post-vetting `n_on = 0`).
- **Thermal luminosity & effective probe radius (nominal; apply $\times 1.41$ $R_{\text{eff}}$ / $\times 2.00$ $L_{\text{th}}$ for $+0.75\text{ mag}$ quadrature-splitting penalty per `GRIEF.md`):**
  - At **$d = 550\text{ AU}$**: $T = 300\text{ K} \Rightarrow R_{\text{eff}} \le 83.5\text{ km}, L_{\text{th}} \le 40.3\text{ TW}$; $T = 500\text{ K} \Rightarrow 10.4\text{ km}, 4.80\text{ TW}$; **$T = 800\text{ K} \Rightarrow 3.19\text{ km}, 2.96\text{ TW}$**; $T = 1200\text{ K} \Rightarrow 1.62\text{ km}, 3.85\text{ TW}$.
  - At **$d = 1000\text{ AU}$**: $T = 300\text{ K} \Rightarrow 151.8\text{ km}, 133.1\text{ TW}$; $T = 500\text{ K} \Rightarrow 18.9\text{ km}, 15.9\text{ TW}$; **$T = 800\text{ K} \Rightarrow 5.79\text{ km}, 9.79\text{ TW}$**; $T = 1200\text{ K} \Rightarrow 2.94\text{ km}, 12.7\text{ TW}$.

## 5. Verification
- `pytest -v`: **8 passed** in 1.80s.
- Fresh-clone rerun: verified (see git commit log).
