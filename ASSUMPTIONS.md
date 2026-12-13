# ASSUMPTIONS.md — Audit of Implicit Assumptions

Every implicit assumption in the Solar Gravitational Lens (SGL) focal-line CatWISE2020 search is listed below with either a mathematical/numerical proof or a concrete counterexample.

---

## A1. Antipodal Proper-Motion Sign Law
- **Assumption:** The antipodal focal line $-\hat{u}_S(t)$ of a star with proper motion $(\mu_{\alpha^*, S}, \mu_{\delta, S})$ moves with $(\mu_{\alpha^*, A}, \mu_{\delta, A}) = (+\mu_{\alpha^*, S}, -\mu_{\delta, S})$.
- **Proof:** At the antipode $(\alpha_A, \delta_A) = (\alpha_S + \pi, -\delta_S)$, the local orthonormal tangent basis satisfies $\hat{e}_\alpha(\alpha_A, \delta_A) = -\hat{e}_\alpha(\alpha_S, \delta_S)$ while $\hat{e}_\delta(\alpha_A, \delta_A) = +\hat{e}_\delta(\alpha_S, \delta_S)$. Differentiating $\hat{u}_A = -\hat{u}_S$ yields $\dot{\hat{u}}_A = -\mu_{\alpha^*, S}\hat{e}_\alpha(S) - \mu_{\delta, S}\hat{e}_\delta(S) = +\mu_{\alpha^*, S}\hat{e}_\alpha(A) - \mu_{\delta, S}\hat{e}_\delta(A)$.
- **Verification:** Verified to $< 0.01''/\text{yr}$ (residual geodesic curvature over 15.4 yr) across all 11 stars in `tests/test_sgl_search.py::test_antipode_exact_180_deg_and_pm_sign_law`.

## A2. Geodesic Propagation from J2000.0 to CatWISE2020 Reference Epoch (J2015.405) Neglects Perspective Acceleration
- **Assumption:** Propagating J2000 ICRS star positions to CatWISE2020's reference epoch MJD 57170.0 (2015.405, $\Delta t = 15.405\text{ yr}$) at constant angular velocity is accurate to $\ll R_{\text{cone}}$.
- **Numerical check:** The worst-case target is Barnard's Star ($v_r = -110.5\text{ km/s}$, $\mu = 10.36''/\text{yr}$, $d = 1.828\text{ pc}$), whose perspective acceleration is $\dot{\mu} = -2 v_r \mu / d \approx +1.28\text{ mas/yr}^2$. Over $\Delta t = 15.405\text{ yr}$, $\frac{1}{2}\dot{\mu}\Delta t^2 = 0.15''$ ($0.033\%$ of $R_{\text{cone}} = 450''$). Safe.

## A3. Solar System Barycenter (SSB) Reflex Motion
- **Assumption:** The Sun's reflex orbit around the SSB does not move the SGL focal line outside our search cone.
- **Numerical check:** Jupiter + Saturn displace the Sun from the SSB by at most $r_{\text{SSB}} \approx 0.010\text{ AU}$. At the minimum SGL focal distance $d = 550\text{ AU}$, the angular shift is $\Delta\theta_{\text{SSB}} = r_{\text{SSB}}/d \le 3.75''$ ($0.83\%$ of $R_{\text{cone}} = 450''$). Safe.

## A4. Cone Radius $R_{\text{cone}} = 450''$ ($7.5'$) Encloses 550–1,000 AU Quadrature Parallax + Focal-Line Offsets
- **Proof:** WISE/NEOWISE observes at $\sim 90^\circ$ solar elongation, where a heliocentric object at distance $d$ is displaced in great-circle angle by $\varpi = 206264.8'' / (d/\text{AU}) \in [206.3'', 375.0'']$ for $d \in [550, 1000]\text{ AU}$ (independent of ecliptic latitude $\beta$ in great-circle angle). Adding SSB reflex ($\le 3.8''$), exoplanet offset ($\le 10''$ for $a \le 13\text{ AU}$ at 1.3 pc), and half-baseline PM drift ($\le 41''$ for Barnard's Star) totals $\le 430'' < 450''$.
- **Concrete counterexample:** Any probe at $d < 460\text{ AU}$ (closer than the $547.8\text{ AU}$ solar gravitational focus) or targeting a companion $> 200\text{ AU}$ from the primary star would fall outside $R_{\text{cone}} = 450''$.

## A5. CatWISE2020 Full-Depth Coadd Detectability of High-Parallax / High-PM SGL Probes (CRITICAL COUNTEREXAMPLE)
- **Assumption:** A probe at 550–1,000 AU tracking an SGL focal line is detected in CatWISE2020 with the same efficiency as a slow-moving point source.
- **Concrete counterexample (two effects):**
  1. **Quadrature parallax splitting:** At $d = 550$–1,000 AU, the 6-month ascending vs descending parallax jump is $2\varpi = 6.9'$–$12.5' \gg 6''$ WISE PSF. Thus a stationary/tracking probe appears in only **half** of the passes at each quadrature position, reducing full-depth unWISE coadd SNR by $\sim \sqrt{2}$ ($\sim 0.38$–$0.75\text{ mag}$ shallower effective limit than stationary sources) and suppressing the `delon` offset between ascending/descending scans of the *same* catalog entry (each quadrature image is a separate catalog entry unless parallax is $< 6''$).
  2. **High-PM coadd smearing:** Eight of our 11 focal lines have target-star proper motions $\mu_S > 1.5''/\text{yr}$ (up to $10.36''/\text{yr}$ for Barnard's Star and $8.15''/\text{yr}$ for WISE 0855). Over CatWISE2020's 8-year baseline (2010–2018), a probe tracking at $\mu_S = 3$–$10''/\text{yr}$ traverses $24''$–$83''$ ($4$–$14$ WISE PSFs), smearing out in the full-depth unWISE coadd!
- **Mitigation & Disclosure:** Our upper limits rigorously apply to (a) probes with apparent secular motion $\mu \lesssim 2''/\text{yr}$ (fully covering Sirius, Ross 154, Ross 248, and any stationary/slow-drifting relay near the focal line) and (b) bright probes ($\sim 0.75\text{ mag}$ brighter than the stationary 90% limit to account for half-epoch quadrature splitting). Full sensitivity to $\mu > 2''/\text{yr}$ SGL trackers requires single-epoch NEOWISE tracklet linking (outside CatWISE2020's coadd pipeline), which is explicitly disclosed in `GRIEF.md`.

## A6. Matched $\pm 15^\circ$ Ecliptic-Longitude Control Cones Balance Background Density
- **Assumption:** Shifting by $\pm 15^\circ$ in ecliptic longitude at identical ecliptic latitude yields an unbiased background rate for the on-line cones.
- **Concrete counterexample (discovered pre-freeze):** `proxima_cen` ($b = +1.92^\circ$) and `alpha_cen_ab` ($b = +0.67^\circ$) sit right on the Galactic plane, so shifting $\lambda \pm 15^\circ$ moves BOTH control cones off the plane (mean $|b| \approx 7.9^\circ$ and $8.2^\circ$), reducing total stellar crowding in those control cones relative to the target cones.
- **Mitigation:** Model C evaluates BOTH equal-area ($\alpha = 0.5$) AND crowding-normalized ($\alpha_{\text{crowd}} = N_{\text{tot,on}} / N_{\text{tot,off}}$) Li & Ma likelihood ratios, preventing Galactic-plane crowding from mimicking a technosignature excess.

## A7. Isothermal Blackbody Photometry in Monochromatic WISE Bands
- **Assumption:** Monochromatic effective wavelengths ($\lambda_1 = 3.3526\,\mu\text{m}$, $\lambda_2 = 4.6028\,\mu\text{m}$) with $\varepsilon = 1$ accurately map $W2$ magnitude to $(R_{\text{eff}}, L_{\text{th}})$.
- **Numerical check & counterexample:** For $T \ge 400\text{ K}$, monochromatic fluxes match full WISE Relative Spectral Response (RSR) integration to $\lesssim 0.15\text{ mag}$ (Jarrett et al. 2011). At $T \le 300\text{ K}$, the steep Wien exponential across the wide W1/W2 bandpasses introduces a $\sim 0.25$–$0.35\text{ mag}$ color correction. Cold ($T < 200\text{ K}$) or narrowband/beamed radiators are unconstrained by W1/W2.
