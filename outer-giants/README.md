# Outer giant-planet candidates around HD 216770, HD 128356 and HD 44219

Archival velocities and astrometry favor additional giant companions in three known systems. None completed all the planned tests. We recover a previously reported period for HD 216770 b and favor a shorter period for HD 128356 b.

| Object | One orbit | Mass (Jupiters) | Distance from star (Sun to Earth = 1) | How strong |
|---|---|---|---|---|
| **HD 44219 c** | 18.0 years (16.8 to 28) | 4.8 (4.0 to 6.1) | 7.1 | Candidate: the curve is strong, but the turn rests on seven late nights, and the positions fit poorly |
| **HD 216770 c** | about 41 years (28 to 81) | 4.5 (3.4 to 6.0); at least 1.8 from speeds alone | about 11.5 | Candidate, already catalogued by others: clear curve, but misses the activity test |
| **HD 128356 c** | about 39 years (30 to 65) | 3.0 (1.9 to 4.6) | about 10.6 | Candidate: the speeds alone do not fix the period, and the activity test is unclear |
| HD 190647, outer signal | near 3,500 days or above 7,000 days | undetermined | | Hint only, below our limit |

We quote medians and central 95% intervals from two pooled joint chains, conditional on the model and the sampled solutions. Distances are semimajor axes. Assumed star masses: 1.08 (HD 44219), 0.90 (HD 216770) and 0.77 Suns (HD 128356). Published values run from 1.00 to 1.20, 0.74 to 0.98 and 0.65 to 0.85, and the planet masses shift with them. The HD 190647 row gives exploratory alternatives. Letters are working labels.

No astronomer has reviewed this yet. All data are public and were taken by other teams.

![Velocities of the three stars with the inner planet removed](outer-planets.png)

The black curve is the highest-posterior sample in the first saved run. Grey curves are sampled outer orbits aligned in velocity. Error bars include fitted jitter. Curves beyond the last points are extrapolations.

## What was known before
We selected these systems because [Exopost](https://exopo.st) (W. Thompson et al., [arXiv:2611.12841](https://arxiv.org/abs/2611.12841)) fitted a planet-mass companion far from the known orbit in each. Its catalogue uses astrometry and Gaia velocity variability. We looked for support in archival velocities. So all three were flagged before us.
- **HD 216770 c:** Do Ó et al. 2026 ([arXiv:2609.37160](https://arxiv.org/abs/2609.37160)) used 16 CORALIE measurements at 15 unique epochs for a sensitivity estimate. Their astrometric mass estimate was 4.6 +33.3/−2.6 Jupiter masses. [exoplanet.eu](https://exoplanet.eu/catalog/hd_216770_c--12568/) lists the candidate. Li et al. 2026 ([arXiv:2611.31419](https://arxiv.org/abs/2611.31419)) reported acceleration and 116.09 days for b. We recover 116.1 days and find curvature over 24 years.
- **HD 44219 c:** Naef et al. 2010 ([arXiv:1008.4600](https://arxiv.org/abs/1008.4600)) found planet b, fitted a drift and suggested a companion with a longer period. Philipot et al. 2023 ([arXiv:2308.05417](https://arxiv.org/abs/2308.05417)) used nearly the same HARPS nights and reported only b. The seven nights after 2015 turn the drift around. Their bisectors follow the speed, and with line-shape terms in each era the period grows to about 38 years.
- **HD 128356 c:** Exopost already flagged a possible distant companion (about 6.3 Jupiter masses at 18.5 AU). Li et al. 2026 ([arXiv:2611.31419](https://arxiv.org/abs/2611.31419)) list a clear Hipparcos–Gaia acceleration for this star (χ² = 17.23) and fit it with planet b alone, seen nearly face-on. We found no earlier named HD 128356 c or published radial-velocity orbit for that outer candidate in the sources checked.

Searched on 2 January 2027: NASA Exoplanet Archive, exoplanet.eu, arXiv, OpenAlex full text, Sciscape, Skydex and the web. ADS and the full text of Zenodo were not covered, so this cannot establish priority.

## What the data say
| Star | Nights | Gain in ln likelihood from an outer orbit | Best of the shuffled copies |
|---|---|---|---|
| HD 216770 | 207 (CORALIE and HARPS, 2000 to 2024) | 66.7 | 12.8 (52 copies) |
| HD 128356 | 121 (CORALIE and HARPS, 1999 to 2024) | 45.8 | 14.4 (74 copies) |
| HD 44219 | 64 (HARPS, 2003 to 2021) | 71.0 | 27.4 (72 copies) |

- The plan asked for 100 shuffled copies. We stopped at the numbers above for time, because every copy got the same full search as the real data. We shuffled standardized residuals within instrument eras after selecting nights, and held the exclusions fixed. The search used approximately 945 to 61,000 days instead of 1,000 to 60,000. The reported log likelihood omits offset penalties used in fitting. The comparisons are per target.
- The fitted extra noise in pre-upgrade HARPS data falls from 11.2 to 1.9 m/s for HD 216770, 9.1 to 2.0 for HD 128356 and 5.6 to 1.7 for HD 44219.
- The 17.4-year HARPS baseline of HD 44219 covers nearly one nominal cycle. Its mass stays similar without the single 2015 night at the bottom of the curve (4.8, 3.8 to 6.3), with the HARPS step of 2015 left free (4.9, 3.6 to 6.3) and without Hipparcos (5.1, 3.4 to 6.7).
- A second AI model (GPT-6.3 Astra) fitted overlapping data, including three nights later clipped from the main fits, without seeing our numbers. It found 3.7 (2.5 to 5.2), 3.15 (1.8 to 4.5) and 4.8 (4.0 to 5.8) Jupiters for HD 216770, HD 128356 and HD 44219, respectively. The blind fits are a consistency check, not an independent confirmation.
- Single-companion checks recovered periods close to published values for HD 217107 c (5,228 days, published 5,139) and HD 68475 b (7,884 days, published 7,832).

## Revisiting the known periods
- **HD 128356 b:** our 121 nights favor 290.7 days (joint 95% interval 290.59 to 290.81), even in a velocity fit with just one orbit. Earlier papers found about 298 days ([Jenkins et al. 2017](https://arxiv.org/abs/1603.09391), [Morgan et al. 2025](https://arxiv.org/abs/2510.02564), [Li et al. 2026](https://arxiv.org/abs/2611.31419)). HARPS alone favors 298 days with one orbit and barely distinguishes the periods with two. CORALIE strongly favors 290.7, including the 65 nights from 2015 to 2024. In the combined two-orbit fit the log likelihood advantage exceeds 100. We did not include the additional MINERVA-Australis data used by Morgan et al. The reason for the discrepancy remains open.
- **HD 216770 b:** 116.1 days, as Li et al. 2026 found, not 118.45 (the NASA archive) or 123.6 (Morgan et al. 2025).
- **HD 190647 b:** with the adopted HARPS step, b favors about 871 days, near the shorter of the 879- and 1,176-day alternatives of [Barbato et al. 2018](https://arxiv.org/abs/1804.08329). Against the better one-planet fit, adding an outer orbit gains 13.6, below 15. Activity and period ambiguity remain.

## Where the rule was not met
The rule ([plans/HOSTS-PLAN.md](plans/HOSTS-PLAN.md)) asks for A: a clear gain in the velocities, B: agreement with the positions, C: no sign that the star's own activity makes the signal.
- **HD 216770 misses C.** Line width and contrast in early HARPS spectra follow the slow signal (r = −0.69 and 0.77; the limit is 0.5). Later HARPS width still exceeds the cutoff (r = 0.54), with the opposite sign. CORALIE contrast from 2007 to 2014 also does (−0.60). The gain remains 67.9 with width and bisector terms. The HARPS mask changed from K5 to G2. We allowed a broad offset across the upgrade.
- **HD 44219 has no pass in B.** In the blind check, the joint solution cost about 8.9 more astrometric chi-squared units than a free single orbit. The cutoff was 6. These models differ, and we have no matched two-orbit test of B. Fitting Gaia and velocities without Hipparcos favors a tilt of 139° rather than about 45°. Only seven nights follow the upgrade of 2015. Their bisectors track the slow signal (r ≈ −0.98), so C is uncertain there.
- **HD 128356 is unclear in C.** Four HARPS masks complicate this test. In a blind check, 12 ordinary K5 nights gave |r| ≤ 0.31. Six G2 nights gave a bisector correlation near 0.96, too few to settle the issue. Removing the two nights with anomalous pipeline velocities gives 3.4 (2.2 to 4.7) Jupiter masses. Jenkins et al. also discuss possible magnetic variability near 1,250 days.
- **HD 190647 misses A** (gain 13.6, limit 15).
- **Other systems:** no clear outer signal at HD 4208, HD 205739 and L 168-9. Weak at HD 63454, HD 100777, HIP 12961 and DMPP-6. HD 113538 gained 20.7 but remained unresolved. GJ 3634 shows its long-known drift. HD 19994 was excluded because of its stellar companion. We found no usable RVBank match for TOI-1130.

## Corrections
A third AI model (Gemini 4 Neon) was asked to break these claims before publication. It judged all three weaker than we had written, and the table now says so. Against a simple parabola, a closed orbit gains only 8.0 (HD 216770) and 5.5 (HD 128356) in ln likelihood in its speed fits: the curve is clear, the period is not.

Our first joint fits applied the CORALIE zero points twice, which the second AI model noticed. We refitted the three main systems with both companions together (`code/jfit2.py`). We excluded one HARPS night for HD 44219 (BJD 2454922.5, 48 m/s off in two separate reductions), one CORALIE night each for HD 128356 and HD 216770, and two windows with apparent common CORALIE shifts (MJD 60490.4–60492.9 and 60605.0–60605.9).

## What could test it
These are predicted changes in the outer velocity component alone from mid-2027 to mid-2031, with approximate 95% model ranges. Remove the inner signal before comparing observations.
- HD 44219: down by about 34 (1 to 52) m/s, after a maximum around 2025.
- HD 128356: up by about 12 (3 to 28) m/s. HD 216770: up by about 10 (4 to 23) m/s.

## Files
- `recheck.py`: refits the velocities alone in under a minute (`python3 recheck.py`, needs NumPy, pandas and SciPy). The simple fit restricts each inner period to ±1.5% of the stated starting value. It does not test the competing published periods or reproduce the shuffle gains, masses or forecasts. For HD 128356 the best outer period reaches the 40,000-day ceiling.
- `data/`: nightly velocities with line width, bisector and contrast. CORALIE from ESO file headers, zero points removed. HARPS from the public HARPS RVBank. An estimated HARPS step is removed for HD 44219 (48.5 m/s) and HD 190647 (−27.7 m/s). We combined a reference step from 76 quiet stars with each target's template and pipeline velocities to estimate it. Velocity, uncertainty, line width and bisector are in m/s for both instruments. Contrast is in percent. Diagnostic zero points depend on instrument and mask.
- `plans/`: the rules with SHA-256 sums. They were kept locally, so the dates rest on our word. The original hash path `exo/HOSTS-PLAN-2.md` refers to `plans/HOSTS-PLAN-2.md` here.
- `code/`: our scripts, to be read. They need more local files.

## Credit
CORALIE: Geneva Observatory. HARPS: ESO programmes 072.C-0488, 183.C-0972, 192.C-0852, 097.C-0090, 099.C-0491, 0100.C-0414, 0101.C-0232, 0102.C-0338, 0103.C-0548 and 60.A-9700 (HD 216770); 079.C-0927, 081.C-0148, 084.C-0228, 087.C-0368, 088.C-0662, 089.C-0497, 091.C-0866 and 091.D-0469 (HD 128356); 072.C-0488, 183.C-0972, 090.C-0421, 099.C-0458, 0100.C-0097, 0101.C-0379 and 106.21R4 (HD 44219); all through the HARPS RVBank of T. Trifonov and team. Positions: ESA Gaia DR4 and Hipparcos; calibration by Brandt 2021. Outer candidates: Exopost, Do Ó et al. 2026 (HD 216770) and Naef et al. 2010 (HD 44219).
Velocity analysis: Mrigank (@mrigankswork) with Claude and GPT models, 2 January 2027.
