# Blind Verification Plan — TOI-503 b Spin–Orbit Alignment (KPF, 2025-02-10)

## 1. Objective & Blinding
Determine independently from the public Keck/KPF Level-1 spectra of TOI-503 taken on 2025-02-10 (plus local TESS photometry and the discovery paper Šubjak et al. 2020, arXiv:1909.07984) whether TOI-503 b orbits prograde or retrograde relative to its Am-type host star's rotation, and measure the sky-projected spin–orbit angle $\lambda$ with a full, honest total uncertainty. All files listed in the blinding rule in `hunt5/astra/` remain unopened until `STEP1.md` is completed.

## 2. Data Inventory & Ephemeris (Pre-Spectroscopy)
- **KPF Level-1 spectra**: Located in `hunt5/astra/l1/KP.20250210.*_L1.fits`. There are 47 files labelled `TOI-503`; the final exposure (`KP.20250210.39841.06_L1.fits`) is an aborted 40.3 s frame taken at airmass 1.55 with negligible flux (~9 counts) and is excluded *a priori*. The remaining **46 exposures** are 300 s each (`BJD_TDB` 2460716.78345 to 2460716.96502, airmass 1.28 → 1.01 → 1.11). Wavelengths are vacuum; `BARY_CORR/BARYVEL` matches `astropy` to <0.01 m/s ($\lambda_{\rm bary} = \lambda_{\rm obs}(1 + v_{\rm bary}/c)$).
- **Same-night narrow-lined reference star**: 6 KPF exposures of HD 95128 (47 UMa, G1V, $v\sin i \approx 2.8\;\mathrm{km\,s^{-1}}$) taken immediately after TOI-503, usable purely to construct an independent empirical KPF optical metal-line wavelength list (no TOI-503 in-transit information used).
- **Ephemeris & grazing geometry from 7 local TESS sectors** (`fit_tess.py`, 39 complete transits across s0007, s0034, s0044–46, s0071–72; $\chi^2/\mathrm{dof}=1.011$, zero TTVs, RMS O-C = 1.30 min):
  - $P = 3.67735535 \pm 0.00000092\;\mathrm{d}$ (note: Šubjak et al. 2020's single-sector $3.67718 \pm 0.00010\;\mathrm{d}$ is $1.75\sigma$ lower and would drift by ~2.5 hr by 2025; the 7-sector TESS baseline removes this drift completely).
  - $T_{\rm mid, KPF} = 2460716.85354 \pm 0.00034\;\mathrm{BJD}_{\rm TDB}$ ($\pm 0.49\;\mathrm{min}$).
  - $T_{14} = 0.0772\;\mathrm{d}$ (1.85 hr): ingress $T_1 = 2460716.8149$, egress $T_4 = 2460716.8921$.
  - $a/R_* = 7.27 \pm 0.16$, $b = 0.967 \pm 0.009$, $R_p/R_* = 0.077 \pm 0.005$ (cross-checked against Šubjak et al. 2020's $a/R_* = 7.22\pm0.22$ and $7.47\pm0.19$, $b = 0.974^{+0.022}_{-0.015}$ and $0.956\pm0.023$, $R_p/R_* = 0.0805^{+0.015}_{-0.009}$).
  - Orbital RV semi-amplitude $K = 4640 \pm 30\;\mathrm{m\,s^{-1}}$, $e=0$ (Šubjak et al. 2020 Table 6; verified against KPF out-of-transit RVs).
  - Out-of-transit (OOT) baseline: exposures strictly outside $[T_1 - 0.002\,\mathrm{d},\; T_4 + 0.002\,\mathrm{d}]$ (8 pre-transit + 18 post-transit = 26 exposures, or 25 if excluding the nearest ingress/egress frame; both tested).

## 3. Coordinate & Sign Convention
We adopt the standard exoplanet convention (Ohta et al. 2005; Winn et al. 2005; Cegla et al. 2016; Albrecht et al. 2022):
- Impact parameter $b > 0$ (transit across the northern hemisphere $y_p = +b$, moving from $x_p < 0$ at ingress to $x_p > 0$ at egress).
- Projected spin–orbit angle $\lambda \in (-180^\circ, +180^\circ]$ is measured clockwise on the sky from the projected orbital angular momentum $\hat{n}_o$ to the projected stellar spin axis $\hat{n}_*$.
- The sub-planet stellar surface velocity in the stellar rest frame is:
  $$v_{\rm sub}(x, y) = v_0 + v\sin i_* \,(x \cos\lambda - y \sin\lambda)$$
  - $\lambda = 0^\circ$ (prograde aligned): shadow moves blue → red, crossing $v_0$ at $T_{\rm mid}$.
  - $\lambda > 0^\circ$: at mid-transit ($x=0, y \approx +b$), shadow sits on the **blueshifted** side ($v_{\rm sub} < v_0$).
  - $\lambda < 0^\circ$: at mid-transit, shadow sits on the **redshifted** side ($v_{\rm sub} > v_0$).
  - $\lambda = 180^\circ$ (retrograde): shadow moves red → blue.
- Because the transit is grazing ($b \approx 0.97$), at $\lambda \approx 0^\circ$ a shift of $1\;\mathrm{km\,s^{-1}}$ in the stellar velocity zero point $v_0$ shifts $\lambda$ by roughly $\Delta\lambda \approx (180/\pi)/(b_{\rm eff}\,v\sin i_*) \approx 2.3^\circ$–$2.5^\circ$. We will compute $\partial\lambda/\partial v_0$ numerically from our full 2D model.

## 4. Spectral Reduction & Average Line Profiles
1. **Order extraction**: Sum the 3 KPF science slices (`SCI_FLUX1..3`) with inverse-variance weighting (`SCI_VAR1..3`) after verifying slice consistency and checking sky contamination (`SKY_FLUX`). Check nightly wavelength stability via simultaneous etalon (`CAL_FLUX`).
2. **Wavelength masking**: Exclude order edges (first/last 150 pixels), Balmer lines (H$\beta$ $4862.7 \pm 40$ Å, H$\alpha$ $6564.6 \pm 50$ Å), Na D ($5892 \pm 15$ Å), and strong telluric bands (O$_2$ $\gamma$/B/A and H$_2$O bands $>6850$ Å).
3. **Differential continuum normalization**: Divide each exposure's order by the median OOT order spectrum, fit a low-order smooth polynomial to the flux ratio to remove airmass/blaze drift without distorting broad stellar lines, and divide out a common OOT continuum envelope.
4. **Rest-frame shift**: Shift every order to the stellar comoving frame using per-order `BARYVEL` and circular Keplerian reflex velocity $v_{\rm orb}(t) = -K \sin(2\pi (t - T_{\rm mid})/P)$, verifying that the OOT line profiles have zero residual velocity slope.
5. **Two independent line-profile methods**:
   - **Method 1 — Weighted Cross-Correlation Function (CCF)** using an independent empirical metal-line mask derived from narrow, isolated absorption lines in the same-night KPF spectrum of HD 95128 (47 UMa), cross-checked for presence in TOI-503's OOT spectrum (no in-transit data used) and tested with both empirical and uniform weights.
   - **Method 2 — Regularized Least-Squares Deconvolution (LSD)** (Donati et al. 1997; Kochukhov et al. 2010) on the same spectra (plus a second independent mask of strong ionized/neutral A-star metal lines), which explicitly models line blending.
6. **Separate colour bands** (tested independently):
   - **Blue-Green**: 4480–5200 Å (excluding H$\beta$),
   - **Yellow-Green**: 5200–5980 Å (excluding Na D),
   - **Red**: 6000–6840 Å (excluding H$\alpha$ and O$_2$ B-band).

## 5. Missing-Light (Doppler Shadow) Forward Model
- **Stellar zero point $v_0$ and $v\sin i_*$**: Fit a limb-darkened Gray (2005) rotational profile convolved with a Gaussian local profile to $P_{\rm OOT}(v)$. Quantify zero-point systematics $\sigma_{v_0}$ from: (a) profile bisector span across depths (20%–80%), (b) Gray vs Gaussian vs edge-midpoint fits, (c) CCF vs LSD $v_0$, (d) colour-band $v_0$ scatter, and (e) astrophysical center-to-limb convective blueshift / differential rotation allowance for an A7m star.
- **2D numerical disk-integration model** (essential for grazing transits where half the planet overhangs the limb):
  - At each exposure, supersample 5 time steps across the 300 s integration.
  - At each sub-step, integrate over a fine 2D polar/Cartesian grid inside the occulted overlap region ($r_* \le 1$, $|\mathbf{r} - \mathbf{r}_p(t)| \le R_p/R_*$), weighting each element by quadratic limb darkening $I(\mu) = 1 - u_1(1-\mu) - u_2(1-\mu)^2$ (using optical/bandpass-appropriate Claret 2017 coefficients for $T_{\rm eff}=7650$ K, $\log g=4.2$, and testing $\Delta u = \pm 0.15$) and adding a Gaussian local line profile centered at $v_{\rm sub}(x, y)$ with width $\sigma_{\rm loc}$.
  - Normalize by the disk-integrated intensity so the model predicts the exact missing-light bump $M(v, t; \lambda, A, v\sin i_*, \sigma_{\rm loc}, \Delta v_0)$ in $R(v, t) = P(v, t) - P_{\rm OOT}(v)$ (allowing free scale $A$ to absorb center-to-limb equivalent-width changes without biasing $\lambda$, while verifying $A \sim 1$).
- **Correlated noise likelihood**: Measure the empirical velocity-space covariance matrix $\Sigma_v$ (with Ledoit–Wolf/ridge shrinkage for stability on 25–26 OOT frames) directly from the OOT residuals $R_{\rm OOT}(v, t)$ rather than assuming independent velocity pixels! Also compare against diagonal white-noise likelihood and an independent classical/centroid RM velocity fit.

## 6. Pre-Committed Pass Marks & Stress Tests
1. **Detection & Prograde vs Retrograde**:
   - Shadow amplitude $A > 0$ detected at $>5\sigma$ ($\Delta\chi^2 > 25$ over null $R=0$ using the OOT-calibrated correlated likelihood).
   - Prograde ($\cos\lambda > 0$) preferred over best retrograde model ($\cos\lambda < 0$) by $\Delta\chi^2 > 25$ ($>5\sigma$) in BOTH Green and Red bands and in BOTH CCF and LSD.
2. **Colour-band & method consistency**:
   - Blue-Green, Yellow-Green, and Red bands—and CCF vs LSD—must agree in sign and agree in $\lambda$ within $2\sigma$ of combined statistical + zero-point error; any residual scatter is folded into the systematic error budget.
3. **Time-block jackknife**:
   - Leave out (a) ingress third, (b) mid-transit third, (c) egress third, (d) first half vs second half of transit, (e) pre-transit vs post-transit OOT baseline. All subsets must retain prograde motion and remain consistent with the full fit within total error.
4. **Null & Injection-Recovery Tests in Real OOT Data**:
   - **Time-shuffle test** (200 permutations of exposure timestamps): false-positive rate reaching $\Delta\chi^2_{\rm obs}$ must be $<1\%$; check whether shuffled maps yield biased $\lambda$.
   - **OOT-only fake-transit null test**: fitting the transit model to the OOT frames alone must not yield a $>3\sigma$ detection.
   - **Synthetic shadow injection into real OOT frames**: inject shadows at $\lambda_{\rm true} \in \{-30^\circ, -10^\circ, 0^\circ, +10^\circ, +30^\circ, 180^\circ\}$ into the real OOT noise/LPVs; bias must be $<2^\circ$ and empirical recovery RMS sets a floor on the statistical+LPV uncertainty.
5. **Total Error Budget**:
   Quadrature sum of: (1) correlated-noise / OOT-injection statistical error, (2) zero-point velocity uncertainty $\sigma_{v_0} \cdot |\partial\lambda/\partial v_0|$, (3) ephemeris & grazing-geometry propagation ($\sigma_{T_{\rm mid}}, \sigma_b, \sigma_{a/R_*}, \sigma_{R_p/R_*}, \sigma_{v\sin i}, \sigma_{\rm LD}, \sigma_K$), and (4) method/colour-band dispersion.
