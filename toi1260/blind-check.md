# AGREES WITH ONE COMPANION
## Blind spectroscopy
Later minus first night, m/s, order means ± standard error. Bands by central vacuum Å.
Exposure IDs are from files.csv. A12 denotes the whole second night.
```
       4900–5350  5350–5900  6000–6900  7400–8700  adopted green
A12 92.2±10.2 101.7±6.6 77.9±10.4 46.7±18.7 96.7±6.1
A13 112.8±20.1 137.8±21.3 139.3±29.4 149.6±17.9 124.7±14.5
B02 20.6±1.1 18.9±1.9 2.5±3.3 -6.8±6.6 19.8±1.1
B03 15.6±1.3 17.5±2.0 -2.5±4.3 -17.1±17.9 16.5±1.2
C02 6.1±1.2 9.5±3.1 7.2±5.6 -7.6±24.0 10.2±2.0
D02 13.4±1.2 19.0±1.1 6.8±1.8 31.5±8.3 16.5±1.2
D03 14.5±1.0 15.0±0.8 2.2±1.7 28.0±9.8 14.7±0.6
```
A after planet subtraction only (same errors), in column order
day 114 83.7 93.2 69.4 38.2 88.2
day 156 105.8 130.8 132.3 142.6 117.7
Subtract 17 (mean B,D) and 10.2 (C) for the green zero points.
A instrument corrected +79.7 ±20 and +114.5 ±30; also removing planets +71.2 ±20 and +107.5 ±30.
Use shared 10 m/s error in quadrature within those totals for common first night.
Allow roughly 10/15 for calibration transfer and 13/20 for profile, extraction and stellar variability in addition to order noise, rounded up. These allowances are judgments.
 
measure.py maps etalon Fourier shifts across 10 windows/order with separate robust cubic surfaces per camera onto A09, using each slice's own dispersion and exact barycentric multiplier. A07 red assumes zero local drift and is diagnostic only. rv.py and finalrv.py use normalized flux, signal-weighted nightly stacks, symmetric slope projection with cross-gradient normalization, and reject order outliers beyond 5 raw MAD (minimum 5 m/s).
Green controls agree to several m/s despite opposite large barycentric steps and the small solar step. Red to 6900 is useful corroboration but noisier; far red fails badly on D and is sensitive to air. Native nightly scales yield much larger control order scatter and shift the inferred A change by tens of m/s. Common etalon transfer is preferred on controls.
A persists across slices, excluding A07, and in both bright and faint second-night exposures. Smoothing 0.85–2.5 pixels gives 84–100 and 111–126 raw. Split first-night templates fitting depth, slope, curvature and third derivative give 81–95 and 118–142 raw versus D 6–13. Curvature coefficients (velocity in km/s) +0.197 and +0.127 km²/s² versus D −0.012 to +0.001, third derivative +0.010 to +0.064 and +0.088 to +0.149 km³/s³ versus D −0.081 to −0.014. These proxies are noise biased, especially curvature from a noisy template. Profiles are not demonstrably stable. A real shift is favored, but faint-source effects or intrinsic line changes cannot be excluded by bright controls.

## Orbit
Medians and central 68% ranges. The orbit size is the star's semimajor axis, assuming a dark companion.
|Quantity|Positions alone|Positions + old and new speeds|
|---|---:|---:|
|Period, days|1543 [1445,1712]|1540 [1519,1564]|
|Eccentricity|0.55 [0.41,0.70]|0.61 [0.54,0.68]|
|Size, mas|0.134 [0.124,0.147]|0.137 [0.129,0.146]|
|K, m/s|83 [73,100]|90 [81,102]|
|Inclination, degrees|87.7 [84.4,91.0]|87.6 [84.1,90.9]|
|Mass, Jupiters|3.08 [2.83,3.37]|3.18 [2.94,3.42]|
|Change to day 114, m/s|±21 [5,43] in magnitude|+52 [38,69]|
|Change to day 156, m/s|±34 [9,65] in magnitude|+83 [60,107]|

Positions leave the overall sign unknown. Only 3.35% and 2.61% of forecasts reach the respective measured magnitudes, 1.82% both, 0.91% both with the observed sign. These compare exact predictions to central measurements without adding measurement noise.
The best joint solution predicts +64 and +95 m/s. The positions' χ² rises from 95.24 to 96.13 (Δ0.89 for 106 scans). This is a good fit despite the unusual forecast.

Conditional on positions and old speeds, ln Bayes factor = +7.81 for the orbital prediction versus zero change in the new measurements. I averaged the two-dimensional Gaussian likelihood over the earlier data's posterior, including both signs, then divided by the same likelihood at zero signal. This tests the new changes, not the existence of an orbit against all other explanations.
With errors multiplied by 1.5 or 2, ln BF falls to +2.71 or +1.23.

I projected out position, motion, parallax and the old velocity offset. I sampled Keplerian ellipses and their four linear sky coefficients, converting the missing depth components to velocities by orthogonality. Priors were log uniform in period (650–10000 days) and size (0.01–3 mas), uniform in eccentricity (0–0.97) and mean anomaly, with random orientations and equal node signs. Stellar mass was Gaussian 0.69±0.04 solar. A separate search below 600 days found a much worse minimum (χ² about 298).
Old speeds include Gaussian sine and cosine coefficients (5 m/s each) at each known planet period, 2 m/s extra white noise and a 9 m/s correlated activity term with 30-day recurrence and 60-day decay. These fixed noise choices are assumptions. The joint importance sample has about 3,000 effective draws. Run orbit.py, sample.py, focus.py and check.py in that order.

**Weakest point.** A13 is one faint exposure. Bright controls cannot calibrate changes in line shape with signal level. The total error budget is estimated, and an unmodeled systematic could weaken the evidence considerably. The data support a common orbit without establishing a unique cause.
