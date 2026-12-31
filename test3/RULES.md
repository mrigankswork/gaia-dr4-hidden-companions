# Test 3: rules and predictions for three more stars, fixed before opening any spectrum

Written on 1 January 2027 (India time). GitHub's push time for this commit is the outside timestamp. When this was pushed we had read only the archive listing of these spectra (target name, time, exposure, signal-to-noise). None had been downloaded.

| star | period (d) | public ESO spectra | what Gaia + TESS predict: swing K (km/s) | implied companion (Jupiters, 95% range) |
|---|---|---|---|---|
| TOI-6700 (TIC 167085203) | 15.518 | 28 FEROS | 7.3 (4.0 to 10.6) | 80 (13 to 148) |
| TOI-3084 (TIC 397423462) | 5.106 | 19 FEROS, 2 HARPS | 7.8 (4.8 to 11.0) | 61 (15 to 108) |
| TIC 250367029.01 | 22.310 | 16 HARPS | 7.4 (4.6 to 10.3) | 73 (15 to 133) |

**These are weak predictions, and we expect most of them to fail.** The three stars were left out of batch 2 because Gaia's velocities fit wrong periods as well as the true one (scan scores 10.6, 11.5 and 10.2, against 11.5, 20.5 and 16.4 at wrong periods). We test them because the archive holds many spectra of each. If the Gaia hint is noise, the companions can still be planets, and the ESO spectra alone may weigh them.

## Question 1: does the Gaia prediction hold?

Predictions: `predictions.csv`, SHA-256 `9abd255dffce4fb734bdcb1844f8cc8a8e31ea084118e62043ff88ca73c1a459`, remade by `predict.py`. Verdicts: `check.py`, the batch 2 rules unchanged.
- **Refuted:** the measured velocities as a set are less likely than 1% under the prediction, or they swing by less than a quarter of the predicted swing.
- **Confirmed:** not refuted, and a constant velocity is rejected at p < 0.0001.
- **Undecided:** anything else.

On 400 made-up orbits per star drawn from the predictions, these rules say "confirmed" for 95 to 97% and "refuted" for the rest. On 400 made-up steady stars they say "refuted" every time.

## Question 2: what do the ESO spectra say on their own?

Gaia plays no part here. Only the TESS period and dip time are used, and they stay fixed.

- **Velocities** (`survey/measure.py`, `survey/combine.py`): cross-correlation with the G2 line list. FEROS zero points come from the oxygen lines of the Earth's atmosphere, weighted by their own error. A spectrum is usable if its dip is at least 5 times the noise and its signal-to-noise is at least 2.
- **Fit** (`survey/fit.py`): swing K, eccentricity, one offset per instrument, extra scatter per instrument, and a straight-line drift if the velocities ask for one before any planet is added.
- **Detected:** K is at least 5 times its error, **and** at most 1 in 1,000 randomly chosen wrong periods and phases fits as well (10,000 tried).
- **Hint:** K is at least 3 times its error, and at most 1 in 100 wrong periods fits as well.
- **Not detected:** anything else. Then we give the 95% upper limit on the mass.
- A detection is downgraded to "moves, but the line shape moves too" if the width or the asymmetry of the lines follows the velocity (p < 0.001). That would point to a blended star or to spots.

Tried on made-up stars with the real observing times and signal-to-noise of open TESS candidates (`survey/fake.py`; 160 stars per row without a planet, 40 per row with one):

| made-up star | HARPS: detected / hint / nothing | FEROS: detected / hint / nothing |
|---|---|---|
| no planet, steady | 0 / 0 / 160 | 0 / 0 / 160 |
| no planet, star wanders (20 m/s HARPS, 100 m/s FEROS) | 1 / 0 / 159 | 0 / 1 / 159 |
| planet, K = 10 m/s | 15 / 11 / 14 | |
| planet, K = 20 m/s | 30 / 8 / 2 | |
| planet, K = 40 m/s | 33 / 4 / 3 | |
| planet, K = 100 m/s | | 2 / 10 / 28 |
| planet, K = 200 m/s | | 11 / 19 / 10 |
| planet, K = 400 m/s | | 30 / 9 / 1 |

So a detection is rarely false, HARPS reaches planets of tens of Earth masses, and FEROS reaches only heavy planets and brown dwarfs. That test used 1,000 wrong periods per star.

Checks on real data before posting: on the 23 public HARPS spectra of TOI-1036 this code gives K = 11.9 ± 1.3 m/s, against 11.3 ± 1.0 m/s from the observatory's own velocities (`toi-1036b/`). On TOI-6618 it gives 38.8 Jupiter masses, as in batch 2.

**What a result would mean.** A detection says that something of that mass moves the star in step with the TESS dips. It is not a confirmed planet: no expert has reviewed any of this. The spectra belong to the teams who proposed them, and we will name the programmes. We had not searched the literature for masses of these three when this was written.

All verdicts will be reported, including the failures.
