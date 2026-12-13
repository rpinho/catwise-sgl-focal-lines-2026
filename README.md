# Blind CatWISE2020 Search for Thermal Technosignatures Along the Solar Gravitational Lens Focal Lines of the 10 Nearest Stellar Systems

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25163331.svg)](https://doi.org/10.5281/zenodo.25163331)

A blind, pre-registered mid-infrared technosignature search of public **CatWISE2020** (`catwise_2020`, MJD 57170.0 = J2015.405, IRSA TAP) along the **11 Solar Gravitational Lens (SGL) focal-line target cones** ($R = 450'' = 7.5'$) directly antipodal to the **10 nearest stellar systems** (`28,818` sources), controlled against **22 matched off-line cones** at $\pm 15^\circ$ ecliptic longitude and identical ecliptic latitude (`56,228` sources).

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; pipeline implementation, statistical analysis, and independent blind `CLEAN_ROOM` refereeing were performed with AI assistance; all counts, controls, and 95% CL upper limits are reproduced bit-for-bit (`sha256_canonical = d0fea27a0f2802c184cc2ba4f742ae25a4443b2b926fdd58be31a221c91b850b`) from public IRSA CatWISE2020 TAP catalogs and locked by 8 automated pytest regression tests. Not externally peer-reviewed.
- **Independent Blind Audit:** **`VERDICT: ACCEPT`** in Round 1 ([`REFEREE_R1.md`](REFEREE_R1.md)), with zero post-freeze modifications to `src/` or `FREEZE.md`.

---

## Headline Result

**Clean null result (`0` surviving SGL probe candidates across `11` focal lines / `28,818` on-line sources vs `22` matched off-line cones / `56,228` sources):**

- **Pre-freeze off-line baseline (`22` cones, `56,228` sources):** **`0 / 56,228`** hits in primary channel `Model A ∩ B` (per-source FPR $< 1.8 \times 10^{-5}$; split-half `FAR(p < 0.01) = 0.000`; synthetic probe recovery `98.83%` for $W2 \le 16.60\text{ mag}$).
- **Unblinded primary channel (`Model A ∩ B`):** **`2` raw on-line hits vs `0` off-line hits** ($\sigma_{\text{LiMa}} = +2.08$, exact one-sided crowding-normalized $p = 0.1148$, far below the pre-registered $p < 0.001$ threshold).
- **Falsification of both raw hits:** Individual inspection of the CatWISE2020 source rows confirms both are unambiguous deblending / `par_pm` artifacts:
  1. `3427p530_b0-119678` (`luhman_16__target`, $b = -5.29^\circ$): `4.96"` from a 1.85-mag brighter star (`3427p530_b0-062541`), `4.76"` from an opposite-PM recoil neighbor (`3427p530_b0-176747`), zero ecliptic parallax (`delon = -0.045 ± 0.517"`, `0.09σ`), anti-aligned PM ($\cos\Delta\phi = -0.900$). Confirmed Galactic-plane deblending artifact.
  2. `2045p181_b0-049553` (`luyten_726_8__target`, $b = +75.69^\circ$): unphysical `5.7σ` ecliptic-latitude jump (`delat = -3.332 ± 0.583"`, `delonsnr = 1.58`, $|\text{delat}|/|\text{delon}| = 3.88$), `9.40"` from a brighter stationary neighbor (`2045p181_b0-006611`, Gaia $G = 17.49$), AllWISE `J133904.21+175725.2` ($W2 - W3 = +4.28$). Confirmed spurious `par_pm` blend.
- **Surviving SGL probe candidates:** **`0`**.
- **Completeness-corrected 95% CL focal-line occupancy** ($W2_{90} = 16.60\text{ mag}$, $C = 98.83\%$, $N_{\text{cones}} = 11$):
  - **Post-vetting (`n_on = 0`):** **$\lambda_{95} \le 0.276$ per focal line**
  - **Pre-vetting (`n_on = 2`):** **$\lambda_{95} \le 0.579$ per focal line**
- **Completeness-corrected 95% CL thermal emission & effective radius bounds** ($\varepsilon = 1$, nominal; apply $\times 1.41$ in $R_{\text{eff}}$ and $\times 2.00$ in $L_{\text{th}}$ for the $+0.75\text{ mag}$ quadrature-splitting penalty per [`GRIEF.md`](GRIEF.md)):

| Blackbody $T$ | $d = 550\text{ AU}$ ($R_{\text{eff}}$) | $d = 550\text{ AU}$ ($L_{\text{th}}$) | $d = 1{,}000\text{ AU}$ ($R_{\text{eff}}$) | $d = 1{,}000\text{ AU}$ ($L_{\text{th}}$) |
|---:|---:|---:|---:|---:|
| `300 K` | `<= 83.5 km` | `<= 40.3 TW` | `<= 151.8 km` | `<= 133.1 TW` |
| `500 K` | `<= 10.4 km` | `<= 4.80 TW` | `<= 18.9 km` | `<= 15.9 TW` |
| **`800 K` (optimal W2)** | **`<= 3.19 km`** | **`<= 2.96 TW`** | **`<= 5.79 km`** | **`<= 9.79 TW`** |
| `1200 K` | `<= 1.62 km` | `<= 3.85 TW` | `<= 2.94 km` | `<= 12.7 TW` |

### Key Physical Caveats (see [`GRIEF.md`](GRIEF.md) & [`ASSUMPTIONS.md`](ASSUMPTIONS.md))

1. **Fast-PM unWISE coadd smearing:** 8 of 11 focal lines have stellar proper motions $\mu_S = 2.79\text{--}10.39''/\text{yr}$ ($22''\text{--}83''$ over the 8-year baseline), which smears full-depth unWISE coadds for fast-tracking probes; CatWISE2020 limits strictly cover $\mu \lesssim 2''/\text{yr}$ (Sirius, Ross 154, Ross 248, or slow-drifting relays).
2. **Quadrature parallax splitting:** Annual parallax at $550\text{--}1{,}000\text{ AU}$ ($2\varpi = 6.9'\text{--}12.5'$) splits ascending/descending WISE scans across the sky, imposing an effective $+0.38\text{--}0.75\text{ mag}$ depth penalty ($\times 1.41$ in $R_{\text{eff}}$, $\times 2.00$ in $L_{\text{th}}$).
3. **Physical regime:** CatWISE2020 constrains macroscopic, kilometer-scale, terawatt-class thermal emitters — not meter-scale or kilowatt-class robotic probes.

---

## Pre-Unblinding Controls & Unblinded Summary

| Channel / Control | On-Line (`11` cones, `28,818` src) | Off-Line (`22` cones, `56,228` src) | Exact One-Sided $p$ / Rate |
|---|---:|---:|---|
| Synthetic SGL probes ($W2 \le 16.60$, $n = 2{,}305$) | — | — | `98.83%` recovery (`Model A ∩ B`) |
| Synthetic contaminants ($n = 500$: AGN, hot stars, artifacts) | — | — | `0.00%` FPR (`Model A ∩ B`) |
| Model A (Kinematic, secondary diagnostic) | `14` | `33` | $p = 0.770$ ($\sigma_{\text{LiMa}} = -0.60$) |
| Model B (Thermal + Vetter, secondary) | `21` | `30` | $p = 0.170$ ($\sigma_{\text{LiMa}} = +1.08$) |
| **Model A $\cap$ B (Primary, pre-vetting)** | **`2`** | **`0`** | **$p = 0.1148$ ($\sigma_{\text{LiMa}} = +2.08$)** |
| **Model A $\cap$ B (Primary, post-vetting)** | **`0`** | **`0`** | **Clean null** |

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # Antipodal geometry, smearing & blackbody physics assumptions
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Pre-unblinding freeze specification (committed before unblinding)
├── GRIEF.md                        # Adversarial self-critique (par_pm bug, smearing, quadrature splitting)
├── LICENSE                         # CC-BY-4.0
├── README.md                       # This file
├── REFEREE_R1.md                   # Independent blind CLEAN_ROOM referee audit (VERDICT: ACCEPT)
├── STATUS.md                       # Summary of dataset, calibration, unblinding & 95% CL bounds
├── pyproject.toml                  # Pytest configuration (pythonpath = ["src"])
├── results/
│   ├── calibration_pre_freeze.json # 5,000-trial pre-unblinding calibration & null swarm
│   └── unblind_results.json        # Unblinded counts, Li & Ma stats & 95% CL bounds
├── src/
│   └── sgl_search/
│       ├── __init__.py
│       ├── detectors.py            # Model A (Kinematic), Model B (Thermal+Vetter), Model C (Li & Ma + 95% CL)
│       ├── nulls.py                # 5,000-trial synthetic injection & empirical off-line null swarm
│       ├── physics.py              # WISE W1/W2 blackbody photometry, parallax & SSB reflex
│       ├── pipeline.py             # End-to-end blinded calibration & unblinding CLI
│       ├── tap.py                  # IRSA CatWISE2020 TAP fetcher & hard git-freeze blinding guard
│       └── targets.py              # 10 nearest stellar systems -> 11 antipodal + 22 matched off-line cones
└── tests/
    └── test_sgl_search.py          # 8 permanent pytest regression tests
```

---

## Quick Reproduction

Requires Python 3.10+, `numpy`, `scipy`, `requests`, and `pytest`.

```bash
# 1. Run all 8 permanent regression tests (bare pytest works via pyproject.toml)
pytest -v

# 2. (Optional) Re-fetch all 33 CatWISE2020 cones via IRSA TAP and reproduce results/unblind_results.json
python3 -m sgl_search.pipeline --mode unblind --out results/unblind_rerun.json
```

---

## Citation

If you use this code, protocol, or analysis, please cite:

- Pinho, R. (2026). *Blind CatWISE2020 Search for Thermal Technosignatures Along the Solar Gravitational Lens Focal Lines of the 10 Nearest Stellar Systems* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25163331 (Concept DOI: https://doi.org/10.5281/zenodo.25163330)

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

---

## License

This repository is released under **Creative Commons Attribution 4.0 International (CC BY 4.0)**. See [`LICENSE`](LICENSE).
