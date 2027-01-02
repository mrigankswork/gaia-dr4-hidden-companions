# Four giant-planet signals around HD 823, HD 24045 and HD 136257

Three bright, Sun-like stars, 131 to 165 light years away, swing back and forth as if giant planets pull on them. We found no published velocity orbit or named planet for any of them (searched on 2 January 2027 in the NASA archive, exoplanet.eu, arXiv, GitHub, Sciscape and the web; not in ADS or the full text of Zenodo, and VizieR did not answer).

Letters are working labels. Exopost previously flagged all three long-period candidates from a catalogue fit including astrometry and Gaia velocity variability. We report velocity fits and an additional 415-day candidate. Geneva observers supplied the CORALIE spectra.

| Object | One orbit | Mass (Jupiters) | Distance from star (Sun to Earth = 1) | How strong |
|---|---|---|---|---|
| **HD 823 b** | 14.7 years (5,360 +170/−120 days) | 2.13 +0.17/−0.16 | 5.7 | Strong velocity signal, consistent with the curved path on the sky |
| **HD 24045 b** | 4.0 years (1,463 +18/−19 days) | 1.10 +0.14/−0.13 | 2.4 | Weak candidate: few nights, and one distorted night matters |
| **HD 136257 b** | 415.3 ± 0.7 days | at least 1.15 ± 0.08 | 1.1 | Candidate, from velocities only |
| **HD 136257 c** | 15.4 to 22.7 years with free instrument offsets (median 17.7; 19.1 with constrained offsets) | 3.85 to 7.91 (median 4.8; 5.6 with constrained offsets) | 7.0 to 7.4 | Exploratory candidate: about one orbit covered, sensitive to instrument offsets and line shape |

Distances from the star are semimajor axes. Assumed star masses: 0.87 (HD 823), 0.84 (HD 24045) and 1.10 Suns (HD 136257). Fitted tilts: 65 ± 6° (HD 823 b), 50 ± 10° (HD 24045 b), 76 ± 7° (HD 136257 c). Errors with ± or +/− are approximate central 68% model intervals. Ranges in brackets are 95%.

No astronomer has reviewed this yet. All data are public and were taken by other teams.

**The Geneva team probably knows HD 823 b already.** Its HARPS programme 108.22KV observed 26 systems from a sample chosen for having at least one outer giant planet ([Delisle et al. 2025, arXiv:2509.26232](https://arxiv.org/abs/2509.26232)). HD 823 was observed in that programme. We found no publication of the planet, and we claim no priority over the team that took the data.

![Speeds of the three stars](planets.png)

## How we found them
1. In December 2026 [Exopost](https://exopo.st) (W. Thompson et al., arXiv:2611.12841) fitted the positions of 84,802 stars from Gaia DR4 and Hipparcos automatically. For these three stars it predicts a companion of planet mass: 2.4, 1.1 and 4.9 Jupiters.
2. On 6 November 2026 the archive of the CORALIE spectrograph (Geneva Observatory, 1998 to 2024) became public at ESO.
3. We wrote down a rule, and then looked whether the old CORALIE speeds follow the predicted orbits. We tested 26 stars, then 34 usable stars from a second list of 38.

Gaia's own DR4 catalogue also lists all three stars as moving along curved paths, with catalogue significance 5.6 (HD 823), 6.4 (HD 24045) and 9.9 (HD 136257) (`JerkColour` solutions in `nss_acceleration_astro`, `data/gaia_dr4_acceleration.csv`). We found no Gaia orbital solution for them.

Exopost previously flagged the three long-period candidates, and the spectra belong to the Geneva team. We add velocity fits and an exploratory 415-day candidate. The astrometry does not independently resolve that signal.

## HD 823 b
- 126 CORALIE nights from 2001 to 2024 show two peaks, in 2004–05 and in 2019. On their own they give 5,335 days (the first scan gave 5,350, simple least squares 5,303). None of 200 shuffled copies matched the peak of the circular scan.
- Gaia and Hipparcos positions on their own, without any velocity, give 2,585 to 11,450 days and 1.4 to 4.4 Jupiters. The velocity orbit fits the positions well. Positions alone also allow other periods and tilts.
- We wrote a forecast for the HARPS spectrograph before fitting or plotting its speeds: −5.15 (−6.13 to −4.16) m/s per year. HARPS shows **−4.60 ± 0.74**. Passed. We saw two HARPS and four NIRPS values during header checks before recording the prediction, so this is not strictly blind. The simple recheck gives −4.9 predicted and −4.6 ± 0.8 measured. A fit by another AI model with completely free CORALIE offsets predicts −5.0 (−6.4 to −4.0). Straight-line, parabola and cubic fits all predict a rise instead.
- NIRPS shows −1.9 ± 2.9. That is too noisy to decide.
- Part B of our rule was a near miss: 1.06% of simulated unrelated orbits matched or exceeded our score, and the limit is 1%. Finer integration gives 0.92 to 0.94%. The score was 3.24, or 2.77 if normalized, which is below the threshold of 3 on that scale.
- After 2014 the width of the spectral lines follows the speed in CORALIE (r = 0.63, and 0.43 after removing the orbit). In HARPS it goes the other way (−0.53). Both exceed the limit of 0.5 in part C of our rule. Our script passed part C because it pooled the eras. With width, bisector and contrast terms in each era the orbit stays (5,294 days, 27.0 m/s, predicted HARPS slope −4.4).
- The orbit survives leaving out any of the ten most helpful nights, or all ten together (5,195 days, 21.9 m/s). Leaving out one of the 28 seasons gives 5,211 to 5,334 days, except for the season of late 2003 (5,796 days, with a much more stretched orbit). It needs both peaks: without all data before 2007, or without all data from 2014 to 2024, the period is no longer fixed.
- **The star has its own activity cycle, and it is not the planet.** We measured calcium and hydrogen lines in all 149 CORALIE spectra. The core of the hydrogen line swings with a period near 7.2 years (gain 31.9, best of 60 shuffled copies 15.4), and calcium has a secondary peak near 7.6 years (its strongest, at 22 years, is longer than we can trust). At the planet's period both are weak (gains 5.0 and 2.2). The hydrogen core also leans toward the planet's speed curve (1.7 ± 0.5% for 28 m/s). A cycle of this shape adds about 2.7 ± 0.9 m/s, against 28 m/s for the planet. Calcium and hydrogen terms in each era change the swing from 27.9 to 26.4 m/s. Our rule for this test was written first ([plans/CYCLE-TEST.md](plans/CYCLE-TEST.md)) and says: cycle not supported as the cause. The 7.2-year search came afterwards. This period is close to half of the planet's, so the shape of the orbit (e) may be slightly distorted.
  The hydrogen core was brightest around 2006, 2013 and 2020. The 2013 maximum came while the speed was near its lowest, so activity alone cannot make both speed peaks.
- The quoted errors assume constant velocity offsets within each era. An independent joint fit allowing a residual trend in 2007–14 found +4.4 m/s per year and shifted the period from 5,319 to 5,219 days and the mass from 2.22 to 2.37 Jupiters. The activity cycle explains only part of this trend. HARPS favors the constant-offset prediction.

![HD 823: one planet orbit in 14.7 years above, the star's own 7.2-year activity cycle below](activity-cycle.png)

Top: CORALIE speeds with a simple one-planet fit. Bottom: brightness of the hydrogen line core, small dots for nights, squares for groups of at least three nights.

## HD 24045 b
- 44 CORALIE nights from December 2000 to August 2023 pass the rule as we ran it. One of 200 shuffled copies matched or beat the peak, and 0.46% of unrelated orbits matched or beat the score of part B. Checked era by era, the star misses part C.
- The positions on their own give 1,366 to 2,518 days and 0.75 to 1.81 Jupiters (95%). Velocities alone favour about 1,470 days.
- The data are sparse, so the shape of the orbit is poorly known: e = 0.42 in the joint fit, 0.65 in simple least squares. With line-shape terms in each era it drops to about 0.15. The highest night (MJD 55613.58) has an unusually broad line (131 m/s above its era's median). Without it, the best velocity fit is a very eccentric 54-day orbit, slightly ahead of the 4-year one.
- In a wide search of the velocities a 54-day period does nearly as well. Our fit to the positions starts at 300 days, so it does not test 54 days directly.
- Line width (2007 to 2014, r about 0.63) and line contrast (before 2007, r about −0.82) follow the speed. Activity remains a concern.

## HD 136257 b and c
- This star **failed** our rule, which allowed one planet. We tried two planets after seeing that, so this is an exploratory result.
- Two planets fit far better than one. In the simple check in `recheck.py`, penalized chi-squared falls from 431 to 93 for 88 nights. Starting at 415, 837, 334 and 207 days gives local fits at 415.4, 832.7, 327.4 and 207.3 days with scores 93, 218, 255 and 229.
- The 415-day signal shows up in both halves of the data (417 and 413 days). The line width, bisector and contrast show no compelling 415-day peak. A later search of the residuals missed its own threshold (gain 13.9, needed 20).
- The acceleration is consistent with the outer candidate. The tilt of the inner orbit is unknown, so its mass is a minimum.
- The 20.3-year baseline spans roughly one nominal outer cycle, with uneven coverage. One blind fit allowed up to 13 Jupiters.

## Controls and failures
- We revised part B of the rule after known systems failed it, and before opening any test star ([plans/AMENDMENT-1.md](plans/AMENDMENT-1.md)). All five calibration systems then passed (HD 92788, HD 39091, HD 89839, HD 117207, HD 23079). They shaped the rule, so they do not validate it independently.
- What we ran differs from the written plan in four ways. For part A we shuffled nights within each instrument era and compared peaks of circular orbits; the plan said the best eccentric orbit. The orbit fit had a small penalty on eccentricity (4e²) that the plan does not mention. For part B we used an unnormalized score and compared period, phase and size against 20,000 simulated unrelated orbits. For part C we pooled the eras with one slope, which hides a correlation inside one era. These fractions are comparisons for one star, not the chance that a planet is false.
- With the script as run, HD 24045 alone passed and HD 823 narrowly missed part B. Checked era by era, both exceed the limit of part C. No star of the second batch passed.
- HD 361 came out with a planet of 4.3 Jupiters. It had already been published in November 2026 (arXiv:2611.31419 and arXiv:2611.35711).
- We excluded two 2024 windows affected by apparent common velocity shifts of roughly 100 to 200 m/s (MJD 60490.4–60492.9 and 60605.0–60605.9). One further night each for HD 823 and HD 136257 was clipped at 5σ. Two HD 823 nights that lie about 50 m/s high (MJD 53347.59 and 53362.57) stayed in; without them the orbit is almost the same (5,330 days, 27.4 m/s). Four HD 136257 nights received barycentric corrections. The files in `data/` hold the selected nights.
- A second AI model (GPT-6.3 Astra) refitted the data without seeing our numbers and recovered similar signals, with appreciable uncertainty in the outer orbit of HD 136257. It also found faults in our test code. We reran the screen after the corrections listed in [plans/CORRECTIONS.md](plans/CORRECTIONS.md). The circular shuffle test and the unnormalized score remain. Two AI models on the same data are not an independent confirmation.
- On 2 January 2027 two AI models (GPT-6.3 Astra and Gemini 4 Neon) were asked to break these claims before publication. HD 823 b survived both. HD 24045 b and HD 136257 c were judged weaker than we had written, and the text now says so.
- We have no calibrated false-positive probability for the full search, including follow-up choices.

## What could test it
Forecasts from our fits (95% ranges), for anyone with a telescope:
- **HD 823:** the median predicted drop from mid-2027 to mid-2028 is 4.5 (3.6 to 5.7) m/s. The curve bottoms out in late 2030 (2030.2 to 2031.8) and then rises by roughly 56 m/s to early 2034.
- **HD 136257:** with constrained offsets, the inner part of the speed alone is lowest around 4 August 2027 (23 July to 18 August). Weekly nights from March to September could test the turn.
- **HD 24045:** the median date of the next maximum is April 2027, but the 95% range runs from early 2027 to late 2030. More precise nights between July 2027 and March 2028 could constrain the orbit.

## Files
- `recheck.py`: refits the velocities only, in under a minute (`python3 recheck.py`, needs NumPy, pandas and SciPy). It uses 7 m/s extra scatter and 20 m/s offset penalties, so its results differ slightly from our main fits. It does not redo the positions or the forecasts.
- `data/`: nightly speeds, line width, bisector and contrast, from the headers of ESO's public files. `HD823_activity_nights.csv` holds our calcium and hydrogen indices, measured in the spectra (`code/s1d2.py`, `cyc.py`, `cyc2.py`). They are not on a standard scale.
- `plans/`: the rules and the forecast as written, with their SHA-256 sums. They were kept locally, so the dates rest on our word. The last sum in `PLAN.sha256` is for PLAN.md followed by AMENDMENT-1.md. The one before it is for an earlier draft of the amendment that we did not keep.
- `code/`: the scripts we used, to be read. They need more local files, modules such as `ea`, a directory layout and saved chains that are not here. `code/test.py` reads its inputs from the folder in `EXO_DATA_ROOT` (nested path `prior/exo/post/DR4-<id>.parquet`).
- Coordinates (Gaia, catalogue epoch, degrees): HD 823 3.136624, −30.860937; HD 24045 57.298018, −17.971580; HD 136257 230.000842, −8.662682.

## Credit
CORALIE: Geneva Observatory and its observers. HARPS and NIRPS: programmes 108.22KV and 112.25YG (J.-B. Delisle and team), ESO La Silla. ESO's archive lists NIRPS spectra of HD 823 under both programmes. Positions: ESA Gaia DR4 and Hipparcos; calibration by Brandt 2021. Long-period candidates: Exopost. Frame rotation: H. Baacke.
Velocity analysis and the inner candidate of HD 136257: Mrigank (@mrigankswork) with Claude, GPT and Gemini models, 2 January 2027.
