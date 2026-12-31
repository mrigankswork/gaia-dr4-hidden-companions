# HD 108236 blind RV measurement

**b and c are secure.** d and e are tentative (2.6 and 2.5 standard deviations), and f is weak (1.3). I report upper limits for all three. These judgments concern RV detections at known transit phases.

Signed K in m/s, with 1σ uncertainties. GP denotes a quasi-periodic Gaussian process. Single-instrument and white-noise errors condition on fitted noise parameters. The preferred joint GP column averages over noise uncertainty.

|Planet|HARPS GP|ESPRESSO GP|PFS GP|Joint white|Joint GP|
|---|---:|---:|---:|---:|---:|
|b|2.24 ± 0.20|1.84 ± 0.27|1.94 ± 0.26|2.46 ± 0.27|2.14 ± 0.16|
|c|1.56 ± 0.24|2.60 ± 0.46|1.87 ± 0.30|1.63 ± 0.27|1.79 ± 0.20|
|d|0.76 ± 0.31|1.41 ± 0.62|0.27 ± 0.65|0.50 ± 0.29|0.75 ± 0.29|
|e|1.68 ± 0.79|0.13 ± 0.72|2.83 ± 2.29|1.69 ± 0.28|1.42 ± 0.57|
|f|0.80 ± 0.45|−1.28 ± 1.01|1.85 ± 1.04|−0.37 ± 0.31|0.60 ± 0.46|

|Planet|K upper 95% (m/s)|Mass (Earths)|Density (g/cm³)|
|---|---:|---:|---:|
|b|—|4.76 ± 0.39|6.23 ± 0.51|
|c|—|4.69 ± 0.55|2.91 ± 0.34|
|d|1.23|<4.24|—|
|e|2.36|<9.10|—|
|f|1.36|<6.01|—|

I assumed circular, edge-on orbits, fixed README ephemerides and radii, and a Gaussian stellar mass of 0.869 ± 0.050 Suns. Limits are marginal 95th percentiles after conditioning each signed amplitude on positivity. Radius uncertainties were unavailable, so density errors are incomplete. b is consistent with a rocky interior. At nearly the same mass, c’s larger radius favors a substantial low-density component. Density alone cannot separate water-rich material from a light gas envelope or determine core fractions.

## Measurement and fit

I aligned all 158 HARPS spectra on their common barycentric air grid, normalized 5 Å blocks, and projected residuals against a smoothed median template’s Doppler derivative after removing continuum terms. I used 4100–5850 and 5980–6250 Å, clipping discrepant pixels and blocks and weighting by empirical block precision. The HARPS error column was empty of finite values in sampled files. My internal errors use weighted block scatter (median 1.00 m/s). Correlated calibration errors and template reuse can escape that estimate. H.csv includes a relative Hα index. Times use MJD-OBS plus half the exposure, converted with Astropy at La Silla to BJD_TDB.

E.csv retains all 51 ESPRESSO QC header BJDs, CCF velocities, errors and diagnostics. G8 mean velocities in 2020, 2023 and 2024 were 16710.2, 16720.9 and 16664.1 m/s. Widths changed from about 7.30 to 6.67 km/s. I fit separate offsets, leaving the lone 2023 point no amplitude leverage. I excluded only the G2 exposure near MJD 60489.08 (−113 km/s, 56 m/s error, 22.6 km/s width). I used all 33 published PFS rows and separate seasonal offsets for HARPS and PFS.

I fit five negative sines from mid-transit, instrument jitters and seven offsets. The shared GP covariance at lag Δ was A² exp[−Δ²/(2L²) − B sin²(πΔ/R)]. Joint restricted likelihood favored the GP by 76.7 log units over white noise. Best A, L, R, B were 2.96 m/s, 23.9 d, 22.0 d and 4.09. This recurrence overlaps e’s period. PFS alone hit the jitter floor and coherence ceiling, so its small conditional errors deserve caution.

Three short Metropolis chains starting at 22, 28 and 39 d gave consistent joint means. I integrated flat signed linear coefficients, used uniform priors on jitters (0–10 m/s), A (0.1–10 m/s) and R (15–55 d), and log-uniform L (8–150 d) and B (0.1–6). Errors remain conditional on this kernel and common activity response. Eccentricity, transit timing changes and additional systematics could change the limits.

## Stress tests

- A transit-blind sequential sine/cosine search over 2–60 d with 3 m/s jitter found 3.796, 22.255, 6.201, 10.616, 19.659 and 11.556 d. With the transit-trained GP fixed, only b and c appeared among the first six near their expected periods.
- With the joint GP fixed, 4,000 random phases and log-period shifts within ±0.23 per planet beat the true absolute standardized amplitude in 0%, 0%, 0.5%, 2.55% and 12.68% of trials, fitting the other four planets. These correlated comparisons include real signal leakage and are not calibrated false-alarm probabilities.
- Adding 1 m/s sinusoids at those random periods and phases to the velocities and refitting all five plus the injection recovered medians 0.99–1.01 m/s. Central 68% ranges were 0.86–1.14, 0.78–1.24, 0.69–1.30, 0.49–1.53 and 0.57–1.44. This tests the fit with fixed covariance, not extraction or GP retraining.
- Chronological halves gave K of (2.05, 1.61, 0.48, 1.73, −0.06) and (2.31, 2.12, 0.87, 1.25, 1.12). Dropping each of 20 runs separated by gaps over 10 d within each instrument-season gave ranges 2.07–2.19, 1.63–2.01, 0.62–0.97, 1.27–1.81 and 0.43–0.77. Dropping whole seasons widened d to 0.51–0.99 and f to 0.19–1.00. These checks held GP parameters fixed.
- Forcing recurrence from 18 to 40 d on a sparse grid with other noise parameters fixed moved d to 0.19–0.93 and f to −0.13–0.73. The white fit’s apparently strong e signal weakens substantially with correlated noise. I would not infer compositions for d–f.

Reproduce in order with extract.py, fit.py, marginal.py, attack.py and blind.py.
