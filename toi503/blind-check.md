# Blind check, program 2 (Gemini 4 Neon)

It got the question and the public Keck spectra, and was told not to open the first result until it had written down its own (step 1). Then it read the first report and attacked it (step 2). Its text is unchanged below, except for one file path. "Astra" is the AI model that wrote program 1. An AI model working on the same data is not independent confirmation.

---

# STEP 1 — Blind Independent Analysis of TOI-503 b (Keck/KPF, 2025-02-10)

*Written completely blind to all forbidden files in `hunt5/astra/` (`REPORT*`, `SYNC*`, `PLAN-BD*`, `*.log`, `bdfinal*`, `bdnuis*`, `bdstats*`, `total503*`, `zero503*`, `shadow503*`, `final*`).*

## 1. Headline Blind Result
- **Orbit direction**: **Unambiguously PROGRADE** (brown dwarf moves in the same direction as the star's rotation). The Doppler shadow marches monotonically from $-10\;\mathrm{km\,s^{-1}}$ at ingress through $0\;\mathrm{km\,s^{-1}}$ at mid-transit to $+8\;\mathrm{km\,s^{-1}}$ at egress across 16 consecutive in-transit exposures. Prograde is favoured over the best retrograde orbit by $\Delta\chi^2 = 237.9$ (LSD, full band) and $\Delta\chi^2 = 232.4$ (CCF, full band), with $0/200$ time-shuffled trials reaching the observed preference ($p < 0.005$).
- **Projected spin–orbit angle ($\lambda$)**:
  $$\lambda = \mathbf{+1.0^\circ \pm 2.4^\circ}\quad (\text{1}\sigma\text{ honest total error; } \pm 1.6^\circ\text{ empirical/instrumental alone, } \pm 2.9^\circ\text{ if allowing } \pm 1.0\;\mathrm{km\,s^{-1}}\text{ limb CLV})$$
  under the standard exoplanet sign convention ($b > 0$, $v_{\rm sub} = v_0 + v\sin i_*(x\cos\lambda - y\sin\lambda)$; positive $\lambda$ places the mid-transit shadow on the blueshifted side of $v_0$). At mid-transit the shadow is consistent with crossing the stellar rotation center ($\lambda = 0^\circ$ within $0.4\sigma$).
- **Zero-point velocity sensitivity**: Because the crossing is grazing ($b \approx 0.967$, flux-weighted $r_{\rm eff} \approx 0.94$), shifting the stellar velocity zero point $v_0$ by **$1.0\;\mathrm{km\,s^{-1}}$ moves $\lambda$ by $2.45^\circ$** in LSD ($2.49^\circ$ in CCF) with virtually zero change in $\chi^2$ ($\Delta\chi^2 \approx 0.1$).

## 2. Data Used & Independent Ephemeris
- **Raw KPF Level-1 spectra**: All 47 files for `TOI-503` on 2025-02-10 in `hunt5/astra/l1/KP.20250210.*_L1.fits` were inspected. The last file (`KP.20250210.39841.06_L1.fits`, 40.3 s, airmass 1.55, median flux ~9 counts) was excluded *a priori*, leaving **46 valid 300 s exposures** (`BJD_TDB` 2460716.78345–2460716.96502). Simultaneous etalon frames (`CAL_FLUX`) confirm instrumental stability of $1.0\;\mathrm{m\,s^{-1}}$ (Green) and $0.9\;\mathrm{m\,s^{-1}}$ (Red) RMS all night. KPF `BARYVEL` matches `astropy` to $<0.01\;\mathrm{m\,s^{-1}}$; wavelengths are vacuum.
- **TESS 7-sector ephemeris & grazing geometry** (`fit_tess.py`, 39 complete transits in local `tess*.npz` files spanning s0007–s0072, 2019–2023; $\chi^2/\mathrm{dof} = 1.011$, zero TTVs, individual transit RMS O-C = 1.30 min, zero quadratic period drift $\Delta\chi^2 = 0.01$):
  - $P = 3.67735535 \pm 0.00000092\;\mathrm{d}$ (correcting the $1.75\sigma$ low single-sector value $3.67718 \pm 0.00010\;\mathrm{d}$ in Šubjak et al. 2020, which would drift by ~2.5 hr by 2025).
  - $T_{\rm mid, KPF} = 2460716.85354 \pm 0.00034\;\mathrm{BJD}_{\rm TDB}$ ($\pm 0.49\;\mathrm{min}$).
  - $a/R_* = 7.27 \pm 0.16$, $b = 0.967 \pm 0.009$, $R_p/R_* = 0.077 \pm 0.005$, $T_{14} = 0.0772\;\mathrm{d}$ ($1.85\;\mathrm{hr}$), mid-transit depth $3664 \pm 79\;\mathrm{ppm}$ across all 7 sectors.
  - Using $|t - T_{\rm mid}| > T_{14}/2 + 0.0025\;\mathrm{d}$ gives **26 OOT exposures** (8 pre-transit, 18 post-transit) and 20 in-transit exposures (testing 25 OOT / 21 in-transit changes $\lambda$ by $<0.2^\circ$).

## 3. Independent Line Profiles & 2D Missing-Light Model
- **Reduction**: Inverse-variance combination of the 3 KPF science slices, differential continuum normalization relative to the median OOT blaze/continuum, masking order edges, H$\beta$, Na D, H$\alpha$, and telluric bands, shifted into the stellar rest frame using per-order `BARYVEL` and circular Keplerian reflex motion ($K = 4640\;\mathrm{m\,s^{-1}}$, $e=0$; verified by OOT RV RMS = $11.8\;\mathrm{m\,s^{-1}}$ and negligible OOT slope $-2.8\;\mathrm{m\,s^{-1}\,hr^{-1}}$).
- **Line masks & methods**: Built an independent empirical line list of 1,593 narrow metal lines (4490–6855 Å) from the same-night KPF exposures of HD 95128 (47 UMa), plus an Am-star OOT-reweighted version (`lsdAm`, 1,523 lines) weighted strictly by TOI-503's OOT depths. Computed both **weighted CCF** and **regularized LSD** on a $1\;\mathrm{km\,s^{-1}}$ grid across three disjoint colour bands: Blue-Green (4490–5200 Å, 840 lines), Yellow-Green (5200–5980 Å, 513 lines), and Red (5995–6855 Å, 234 lines), plus combined Green and Full bands.
- **OOT stellar line profile**: Gray (2005) rotational fits give $v\sin i_* = 24.5$–$25.3\;\mathrm{km\,s^{-1}}$ (matching Šubjak et al.'s iSpec $25.0 \pm 0.3\;\mathrm{km\,s^{-1}}$), with mild profile asymmetry `BIS(80%-20%)` $= +0.10$ to $+0.20\;\mathrm{km\,s^{-1}}$. Letting $v\sin i_*$ float freely in the shadow fit gives $26.0$–$27.5\;\mathrm{km\,s^{-1}}$ and shifts $\lambda$ by only $-0.1^\circ$.
- **2D numerical grazing model**: 5-point exposure-time supersampling, $21\times 21$ planet-disk integration clipped to $r_* < 1$, bandpass-matched quadratic limb darkening, exact continuum-renormalization term $\frac{\delta f}{1-\delta f}[\mathrm{EW}_{\rm OOT} G_{\rm occ}(v,t) - D_{\rm OOT}(v)]$, and an OOT-calibrated Bartlett-tapered Toeplitz velocity covariance matrix $\Sigma_v$.

## 4. Results Across Colour Bands, Methods & Cross-Checks

| Dataset / Method | $\lambda$ (deg) | Formal 1$\sigma$ (corr.) | Scale $A$ | $\Delta\chi^2_{\rm det}$ | $\Delta\chi^2_{\rm ret-pro}$ |
|---|---:|---:|---:|---:|---:|
| **LSD Full (4490–6855 Å)** [Primary] | **+1.06** | $\pm 0.74$ | 1.00 | 274.3 | 237.9 |
| CCF Full (4490–6855 Å) | +0.75 | $\pm 0.72$ | 1.16 | 269.8 | 232.4 |
| LSD Am-reweighted Full | +0.91 | $\pm 0.84$ | 1.08 | 226.8 | 192.2 |
| **Blue-Green (4490–5200 Å)** — LSD / CCF | +0.83 / +0.85 | $\pm 1.17$ / $\pm 1.05$ | 1.10 / 1.53 | 113.1 / 140.7 | 93.7 / 117.4 |
| **Yellow-Green (5200–5980 Å)** — LSD / CCF | +1.80 / +0.53 | $\pm 1.21$ / $\pm 1.28$ | 0.97 / 0.84 | 114.8 / 83.8 | 104.2 / 75.3 |
| **Red (5995–6855 Å)** — LSD / CCF / Am-LSD | $-2.51$ / $-3.04$ / $-0.02$ | $\pm 3.35$ / $\pm 2.80$ / $\pm 2.8$ | 1.20 / 1.29 / 1.09 | 16.6 / 24.4 / 20.4 | 14.0 / 19.5 / 13.4 |
| 4 km/s Coarse-Binned — LSD / CCF | +1.75 / +1.25 | $\pm 0.62$ / $\pm 0.75$ | — | 293.0 / 240.1 | 254.7 / 206.3 |
| Classical RM RV Anomaly — LSD / CCF | $-1.1$ / $-1.9$ | $\pm 3.0$ / $\pm 4.0$ | 1.08 / 0.91 | 10.9 / 7.8 | 11.4 / 7.5 |

Key observations:
1. The physical missing-light amplitude in LSD is $A = 1.00$ (within 2% of the first-principles TESS transit-depth prediction with zero fudge factors).
2. All colour bands agree within $1.1$–$1.4\sigma$ and independently prefer prograde over retrograde. Red has $6\times$ fewer metal lines and weaker absorption, giving larger error bars.
3. Reweighting the mask to TOI-503's Am line depths shifts $v_0$ by $+0.16\;\mathrm{km\,s^{-1}}$ in Green and $+0.31\;\mathrm{km\,s^{-1}}$ in Red, yet $\lambda$ changes by only $-0.15^\circ$ (`+1.06°` → `+0.91°`), confirming that mask zero-point shifts cancel to first order between $P_{\rm OOT}$ and the shadow.

## 5. Stress Tests, Falsification Checks & Hidden Red Noise
- **Time-block jackknife (`lsd_all`)**: Every subset remains strongly prograde ($\Delta\chi^2_{\rm ret-pro} = 53$–$239$): drop ingress $+0.48^\circ$, drop mid-transit $+2.51^\circ$, drop egress $+1.15^\circ$, first half $+1.56^\circ$, second half $-0.36^\circ$, pre-transit OOT only $+0.15^\circ$, post-transit OOT only $+1.46^\circ$, 25 OOT frames $+0.87^\circ$ to $+1.04^\circ$.
- **Time-shuffling null tests (200 trials)**: Shuffling all 46 timestamps gives median $\Delta\chi^2_{\rm det} = 16.2$, max $72.0$ (real $272.4$, $p < 0.005$) and max $\Delta\chi^2_{\rm ret-pro} = +50.8$ (real $+236.3$, $p < 0.005$). Shuffling only the 20 in-transit timestamps destroys the prograde preference (median $\Delta\chi^2_{\rm ret-pro} = -2.2$, max $+119.0$, $p < 0.005$), proving the positive time-velocity slope is genuine.
- **OOT-only null & fake-signal injection into real 26 OOT frames**:
  - Pure OOT null fit (contiguous post-transit block, no signal): max $\Delta\chi^2_{\rm det} = 3.7$ (across 50 OOT draws: median $3.5$, max $11.2$ — zero false detection!).
  - Injecting synthetic shadows at $\lambda_{\rm true} \in \{-30^\circ, -10^\circ, 0^\circ, +10^\circ, +30^\circ, 180^\circ\}$ into the real OOT noise (50 trials per angle, including 26 contiguous cyclic blocks preserving real time correlations) recovers every angle with **zero bias** ($|\text{bias}| \le 0.13^\circ$).
  - **Crucial finding on noise floor**: Although the formal velocity-correlated error is $\pm 0.74^\circ$ (and naive diagonal white-noise error in `ccf_all` is $\pm 0.58^\circ$), the empirical recovery RMS in contiguous real OOT blocks at $\lambda = 0^\circ$ is **$\pm 1.27^\circ$ (`lsd_all`) to $\pm 1.42^\circ$ (`ccf_all`)**! This $\sim 1.8\times$ inflation is corroborated by the pre-vs-post OOT difference RMS exceeding white-noise expectation by $1.5$–$1.76\times$ and lag-1 OOT time autocorrelation of $+0.19$ in LSD, reflecting mild time-correlated continuum/LPV red noise.

## 6. Sensitivity Matrix & Honest Total Error Budget

| Error Component | Quantitative Basis | Contribution to $\sigma_\lambda$ |
|---|---|---:|
| Statistical + time-correlated red noise / LPV | Contiguous OOT injection RMS at $\lambda=0^\circ$ (`1.27°` LSD, `1.42°` CCF) & jackknife | **1.35°** |
| Reduction / method / baseline specification | CCF vs LSD vs Am-LSD (`±0.16°`), deg-0 vs deg-1 baseline (`0.38°`), coarse binning (`0.5°`) | **0.60°** |
| Empirical profile-center asymmetry ($\sigma_{v_0,\rm emp}$) | Bisector span `0.15–0.19 km/s`, Gray vs Gaussian vs centroid ($\pm 0.15\;\mathrm{km\,s^{-1}} \times 2.45^\circ$) | **0.37°** |
| Ephemeris & grazing geometry + diff. rotation | $\sigma_{T_{\rm mid}} = 0.49\;\mathrm{min}$ (`0.25°`), $b/a/R_p$/LD (`0.03°`), $v\sin i$ (`0.20°`), $\alpha=\pm 0.15$ (`0.24°`) | **0.40°** |
| *Subtotal (empirical / instrumental only)* | *Quadrature sum of above* | ***1.57°*** |
| Astrophysical limb zero-point / CLV ($\Delta v_{\rm CLV}$) | Grazing limb ($\mu \approx 0.34$) vs disk average on 7650 K Am star: $\pm 0.75\;\mathrm{km\,s^{-1}} \times 2.45^\circ$ (degenerate with $\lambda$, $\Delta\chi^2=0.1$) | **1.84°** |
| **Honest Total 1$\sigma$ Error** | Quadrature sum ($\pm 2.9^\circ$ if $\sigma_{\rm CLV} = 1.0\;\mathrm{km\,s^{-1}}$) | **2.4°** |

Diagnostic figure saved at diagnostics.png.


---

HOLDS

## Independent Blind Numbers

A blind reanalysis of the 46 valid 300 s Keck/KPF Level-1 spectra of TOI-503 from 10 February 2025 (excluding the aborted 40 s slew exposure `KP.20250210.39841.06_L1.fits`; 26 out-of-transit and 20 in-transit frames using our own 7-sector, 39-transit TESS ephemeris: $P = 3.67735535 \pm 0.00000092\;\mathrm{d}$, $T_{\rm mid} = 2460716.85354 \pm 0.00034\;\mathrm{BJD}_{\rm TDB}$, $b = 0.967 \pm 0.009$, $a/R_* = 7.27 \pm 0.16$) independently confirms both claims:

- **Direction**: **Unambiguously prograde.** Across 16 consecutive in-transit exposures, the Doppler shadow moves monotonically from $-10\;\mathrm{km\,s^{-1}}$ through $0$ to $+8\;\mathrm{km\,s^{-1}}$. Regularized least-squares deconvolution (LSD, 4490–6855 Å, 1,593 lines from same-night HD 95128 / 47 UMa) prefers prograde over retrograde by $\Delta\chi^2 = 237.9$ (weighted CCF: $232.4$), with $0/200$ time shuffles reaching the observed preference ($p < 0.005$).
- **Projected spin–orbit angle**: **$\lambda = +1.0^\circ \pm 2.4^\circ$** (standard convention: $b > 0$, positive $\lambda$ puts the mid-transit shadow on the blueshifted side). Primary LSD gives $+1.06^\circ$ (missing-light amplitude $A = 1.00$, matching TESS depth to 2%), CCF gives $+0.75^\circ$, Am-reweighted LSD gives $+0.91^\circ$, and an independent classical Rossiter–McLaughlin RV fit gives $-1.1^\circ \pm 3.0^\circ$ ($\Delta\chi^2_{\rm ret-pro} = 11.4$).
- **Colour bands, jackknives & null/injection tests**: Blue-Green (4490–5200 Å: $+0.83^\circ \pm 1.17^\circ$ LSD, $+0.85^\circ \pm 1.05^\circ$ CCF), Yellow-Green (5200–5980 Å: $+1.80^\circ \pm 1.21^\circ$ LSD, $+0.53^\circ \pm 1.28^\circ$ CCF), and Red (5995–6855 Å: $-2.51^\circ \pm 3.35^\circ$ LSD, $-3.04^\circ \pm 2.80^\circ$ CCF, $-0.02^\circ$ Am-LSD) all favour prograde and agree within $1.4\sigma$. Every time-block jackknife stays prograde ($\lambda \in [-0.4^\circ, +2.5^\circ]$). Pure out-of-transit (OOT) fits give no false detection (max $\Delta\chi^2 = 3.7$). Injecting synthetic shadows at $\lambda \in \{-30^\circ, -10^\circ, 0^\circ, +10^\circ, +30^\circ, 180^\circ\}$ into the real 26 OOT frames recovers every angle with $<0.13^\circ$ bias and $1.27^\circ$–$1.42^\circ$ RMS in contiguous blocks.
- **Zero-point sensitivity & total error**: Shifting the stellar velocity zero point $v_0$ by **$1.0\;\mathrm{km\,s^{-1}}$ moves $\lambda$ by $2.45^\circ$** in LSD ($2.49^\circ$ in CCF) with $\Delta\chi^2 = 0.1$. Our $2.4^\circ$ total error combines in quadrature: $1.35^\circ$ empirical statistical + time-correlated red noise (from contiguous OOT injections, $\sim 1.8\times$ above the formal $0.74^\circ$ error due to mild lag-1 OOT time correlation), $0.60^\circ$ method/baseline spread, $0.37^\circ$ profile asymmetry (`BIS` $= 0.15$–$0.19\;\mathrm{km\,s^{-1}}$), $0.40^\circ$ ephemeris/geometry/differential rotation, and $1.84^\circ$ for an unmeasured $\pm 0.75\;\mathrm{km\,s^{-1}}$ center-to-limb velocity shift on a 7650 K Am star ($\pm 1.6^\circ$ without that astrophysical term; $\pm 2.9^\circ$ at $\pm 1.0\;\mathrm{km\,s^{-1}}$).

## Comparison with `REPORT-TOI503.md`

| Quantity | `REPORT-TOI503.md` (Astra) | Blind Check (`STEP1.md`) |
|---|---|---|
| Direction | Prograde ($>7\sigma$, $0/30000$ shuffles) | Prograde ($\Delta\chi^2 = 238$, $0/200$ shuffles) |
| Projected obliquity $\lambda$ | $+0.8^\circ \pm 3.8^\circ$ (`+0.77°`) | $+1.0^\circ \pm 2.4^\circ$ (`+1.06°` LSD, `+0.75°` CCF) |
| 7-sector TESS $T_{\rm mid}$ (BJD) | $2460716.853521$ | $2460716.853539 \pm 0.000337$ ($1.6\;\mathrm{s}$ apart) |
| Sensitivity to $1\;\mathrm{km\,s^{-1}}$ / $1\;\mathrm{min}$ | $2.77^\circ$ / $0.51^\circ$ | $2.45^\circ$ / $0.50^\circ$ |
| Pre- / Post-transit OOT only | $-0.18^\circ$ / $+1.00^\circ$ | $+0.15^\circ$ / $+1.46^\circ$ (LSD), $+0.01^\circ$ / $+1.11^\circ$ (CCF) |
| Shadow width / etalon drift | $6.08\;\mathrm{km\,s^{-1}}$ / $1.48\;\mathrm{m\,s^{-1}}$ | $5.95\;\mathrm{km\,s^{-1}}$ / $1.04\;\mathrm{m\,s^{-1}}$ |

Independent masks, extraction methods, and 2D physical models reproduce the headline $\lambda$ to $0.2^\circ$.

## Attack on Astra's Error Bar and Method

1. **Is the $3.8^\circ$ error fair?** As a conservative bound, yes—it is larger than our $2.4^\circ$–$2.9^\circ$ and does not overstate precision. However, `total503.py` constructs it messily by double-counting statistical noise: it takes the single worst jackknife across *both* templates ($2.24^\circ$ from the secondary `Sun` 8-frame jackknife, vs $1.09^\circ$ for primary `G`) *and* adds $1.36^\circ$ from noisy single-fiber (`fiber 3`, $1/3$ of the flux) and single-sided baseline tests. Its $1.0\;\mathrm{km\,s^{-1}}$ zero-point allowance ($2.77^\circ$) is motivated by a $1.12\;\mathrm{km\,s^{-1}}$ OOT center shift between green sub-bands even though shared mask shifts cancel (their own green sub-bands differ by only $0.10^\circ$ in $\lambda$). That ad hoc $1\;\mathrm{km\,s^{-1}}$ allowance nevertheless serves as a safe proxy for the genuine astrophysical limb-shift uncertainty.
2. **Methodological flaws in Astra's code**:
   - *High-pass filter bias (`shadow.py`)*: Subtracting a $\sigma = 32$ pixel Gaussian ($\sigma \approx 26\;\mathrm{km\,s^{-1}}$) matches TOI-503's full rotational width ($v\sin i \approx 25\text{–}27\;\mathrm{km\,s^{-1}}$), distorting line wings and pulling the fitted along-chord speed down to $A = 21.97\;\mathrm{km\,s^{-1}}$ (below Astra's own Fourier $26.2\;\mathrm{km\,s^{-1}}$ and our free-$v\sin i$ shadow fit $26.0$–$27.5\;\mathrm{km\,s^{-1}}$). That low $A$ artificially inflates Astra's zero-point sensitivity to $2.77^\circ$ instead of $2.45^\circ/(\mathrm{km\,s^{-1}})$.
   - *Single-fiber zero-point bug (`shadow.py` line 40)*: `base` (which defines the velocity origin `vc`) is saved only from slice 1 (`j == 0`) while `mapp` sums all three KPF slices. Raw L1 checks show slices 2–3 sit $\sim 58\;\mathrm{m\,s^{-1}}$ from slice 1 in Green ($\sim 0.14^\circ$), so the damage is minor, but it is a real bug.
   - *1D centroid approximation, white-noise fit, and untested nuisance projection (`model.py`, `bdnuis.py`)*: Astra uses a 1D centroid Gaussian instead of a 2D grazing-crescent disk integral, treats correlated $1\;\mathrm{km\,s^{-1}}$ bins as independent white noise in `least_squares`, and projects out a constant global RV shift across in-transit and OOT frames together without running fake-signal injections at nonzero $\lambda$ to verify it does not pull a real tilt toward $0^\circ$.
3. **Strongest argument against the claim**: Prograde motion on this night is compelling. The strongest sceptical objection is against claiming strict alignment ($\lambda \approx 0^\circ$) to a few degrees from a **single grazing transit**: the brown dwarf clips only the extreme stellar limb ($\mu \approx 0.34$), where any uncalibrated center-to-limb convective/granulation velocity shift on a 7650 K Am star (granulation speeds $1$–$3\;\mathrm{km\,s^{-1}}$) is 100% degenerate with $\lambda$ ($\Delta\chi^2 = 0.1$ per $\mathrm{km\,s^{-1}}$). A $2\;\mathrm{km\,s^{-1}}$ limb shift would put the true $\lambda$ near $5^\circ$–$6^\circ$. Also, true 3D obliquity $\psi$ is unmeasured without $i_*$ (acknowledged in `REPORT-TOI503.md`).

## Earlier Published Claims

Searches of arXiv, ADS, TEPCat, AAS/BAAS abstracts, and GitHub (`TOI-503`, `TOI-503b`, `TIC 186812530`, `TYC 802-751-1`, `BD+13 1880`, `Gaia DR2/DR3 650254479499119232`) found **no published $\lambda$ or Rossiter–McLaughlin measurement**. Šubjak et al. (2020, arXiv:1909.07984), Wong et al. (2020), and Wang et al. (2025, arXiv:2505.21270) do not measure $\lambda$. However, the KPF FITS headers show these 10 Feb 2025 spectra come from **Keck program C327 (PI: Steven Giacalone)** of the **OATMEAL Survey** (Papers I–III on GPX-1, CWW 89, and HIP 33609 appeared in 2024–2025), so a survey-team paper on TOI-503 b may be in preparation.

## What Could Not Be Tested

- A second independent transit night (to rule out a one-night stellar pulsation/spot coincidence).
- 3D atmospheric center-to-limb velocity modeling for a 7650 K Am star at $\mu \approx 0.34$.
- True 3D obliquity $\psi$ (stellar inclination $i_*$ is unknown).
- Unindexed or in-preparation manuscripts/posters from the Keck C327 / OATMEAL team.
