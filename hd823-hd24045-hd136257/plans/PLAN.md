# Do old public velocities follow the orbits that Gaia + Hipparcos predict? (written before any velocity was looked at)
Date: 2 Jan 2027. Predictions: Exopost (W. Thompson et al., arXiv 2611.12841) set DR4GT5 of 22-23 Dec 2026, Gaia DR4 + Hipparcos
positions, no ground velocities. Velocities: ESO archive CORALIE (public since 6 Nov 2026), HARPS, ESPRESSO, NIRPS, and DACE.
Seen so far: numbers of nights only, one single HD 361 speed (header check), and E. Roske's public remarks on HD 8038 and HD 9986
(stellar activity) and HD 35676 ("Gaia's raw speeds show no repeating swing").

## Stars (26), chosen by: Exopost chance > 0.8, mass 0.3-20 Jupiters, >= 9 nights, G < 10.5, no planet in NASA's list, not already on Skydex
HD 361, HD 823, HD 35676, HD 16008 (= HIP 11915: a planet WAS published there in 2015, so it can't be new), HD 136257, HD 1835, HD 109252,
HD 149079, HD 24045, HD 208272, HIP 63157, HD 58111, HIP 76114, HD 19518, HD 160836, HD 139879, HD 126535, HD 298936, HD 135204,
HD 141514, HD 154540, HIP 88316, HD 216402, HD 218750, HD 193901, HD 9986.

## Data rules
Nightly means. Drop speeds with error > 20 m/s or > 5 x the star's median error, and points > 5 robust sigma (MAD) from the median of
their instrument AFTER removing the best orbit-or-constant (one pass). Separate free zero point and jitter for CORALIE98 (to May 2007),
CORALIE07 (to Nov 2014), CORALIE14 (to 2024), CORALIE24, HARPS03, HARPS15 (June 2015 on), ESPRESSO18/19, NIRPS. Sets with < 3 nights dropped.
Check the barycentric correction of every CORALIE file against astropy with Gaia's motion; if it is off by > 2 m/s, correct it.

## Test (all three needed for PASS)
A. Velocities alone: best one-planet orbit (period 100-15,000 d, e < 0.9) against zero points only. Chance of an equal gain in 200 shuffles
   (nights shuffled inside each instrument) < 1 %. Also report the gain over a straight line and a parabola.
B. Agreement with Gaia: mean likelihood of the velocities over Exopost's draws (all companions of a draw, scale R free with a flat-log
   prior 0.3-3) against zero points only: ln odds >= 3, AND larger than in 95 % of 200 copies of the same draws with a random orbital
   phase and random sign, AND best R between 0.5 and 2.
C. Not the star: with FWHM and bisector as extra linear terms (where available) the swing K changes by < 30 %, and neither indicator has a
   correlation |r| > 0.5 with the speeds.
UNDECIDED: A fails but the predicted swing was too small to be seen (expected gain < 10). FAIL: otherwise.
26 stars are tested, so about one false B pass is expected from chance alone; only A+B+C together count. Anything that passes goes to a joint
fit (positions + Hipparcos + velocities), a prior-claim search, and a blind check by a second model. Two AI models are not two observers.
