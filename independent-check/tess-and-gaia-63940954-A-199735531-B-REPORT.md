# Both companions probably lie above the hydrogen-burning boundary

Assuming single hosts and unblended Gaia velocities, A measures **0.0858 ± 0.0117 solar masses**, B **0.0964 (+0.0128/−0.0121)**. Fractions below 0.075 and 0.080 solar masses are **18%, 31%** and **3.9%, 8.6%**, respectively. These are conditional posterior fractions with flat K, e, ω and systemic velocity priors, quoted visit errors and fixed photometric ephemerides. Neither looks planetary.

A has radius 0.106 ± 0.004 solar and log g 5.32 ± 0.07 (cgs). B has radius 0.126 (+0.210/−0.011) and log g 5.21 (+0.10/−0.83). B’s grazing solutions extend toward the radius-ratio search bound 0.35. Its upper error depends strongly on modeling. Intervals combine residual shifts, limb-darkening variation, orbital draws and stellar errors.

## TESS

Times are BJD TDB minus 2457000. Individual trapezoids and errors are in the JSON files.

- **A** has P = 15.478645 ± 0.000017 d, epoch 2122.61436 ± 0.00103. Flat-bottomed dips last roughly 6.9 h at 1426.0754, 2122.6148, 2138.0926, 3964.5729 and 3980.0521. SPOC depths cluster near 0.98%. Common-template odd/even depths are 0.977/0.983%, though independent local baselines give 0.936/1.054% with just one even event. Sector 97 raw aperture depths 0.72–0.86% shrink to 0.27–0.50% after QLP detrending. Used raw timings only for that sector. Coverage around 3949.09 is partial.
- **B** has P = 31.308685 ± 0.000044 d, epoch 1357.71631 ± 0.00233. The supplied 31.256 d loses phase. Short, nearly triangular 2.4 h dips occur at 1357.719, 1389.019, 2109.128, 2140.438, 3204.929, 3925.029 and 4175.496. Common-shape depths in that order are 0.47, 0.52, 0.54, 0.54, 0.63, 0.38 and 0.67%. Odd/even 0.567/0.558%. Constant depth gives p = 0.24 with control-window errors, 0.21 excluding noisy QLP. Detrended QLP alone exaggerates significance. Sector 106 catches only egress.

SPOC phase scans cover all tested boxes outside primary, with empirical local 3σ limits 0.065/0.087% for 4.8/1.32 h. No convincing secondary. Covered half and third phases lack comparable dips. Doubling P worsens RV χ² by 42/74.

## Gaia DR4

Independent eccentric scans (1.5–1000 d, 199 paired shuffles) favor A 7.0236 d (χ² 38.16, 6 exceedances), B 437.34 d (75.02, zero, unstable K at 100 km/s cap). Compatible local minima at 15.486 ± 0.006 and 31.310 ± 0.020 d give 39.33/77.33. Shuffle counts test grid maxima before refinement.

Fixed conjunction fits (K, e, reflex ω, γ, χ²/dof, km/s and degrees) give A (7.18, 0.258, 298.7, 14.37, 40.69/31), B (7.57, 0.625, 93.2, 30.46, 77.51/56).

Solar mass/radius pairs from FLAME, GSP-Phot and TIC (gravity-derived mass) are A 1.069/1.153, 1.052/1.158, 1.00/1.221 and B 1.074/1.548, 1.023/1.533, 1.01/1.553. Adopted FLAME with mass σ 0.05 and radius σ 0.043/0.077. Eccentricity and companion-corrected transit densities 0.67/0.38 overlap stellar 0.98/0.41 g/cm³ within uncertainties.

Difference centroids lie 0.13/0.38 pixel from targets (B only two in-dip frames). Brightest Gaia neighbors within 108″ are 8.38/5.83 mag fainter. B’s red neighbor 44″ away warrants caution. RUWE 1.36 alone cannot establish a tertiary. B’s own reflex motion predicts roughly 0.03 mas and RV drift is 0.06 ± 0.26 km/s/year. Unresolved light, spots and blended spectra remain possible despite zero SB2 flags.
