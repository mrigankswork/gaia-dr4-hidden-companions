# Attack by another AI model (GPT-6.3 Astra)

The model was asked to break the result. It had our draft page, our speeds and the public spectra. Its text is unchanged below. "The team" and "the draft" mean us and the first version of our page. Its script and log names refer to its own working files, which are not in this folder. We corrected the page because of this report. An AI model working on the same data is not independent confirmation.

---

JS 196 b HOLDS | JS 196 c HOLDS | JS 142 b UNSURE

These verdicts concern the evidence for planets. Both JS 196 signals survived my attempts to explain them away. JS 142 has a real-looking signal and a plausible planet, but the period is ambiguous and the survey-wide false-alarm estimate varies with the assumed star noise. None has independent orbital confirmation. **The proposed February–April test is too strict.** A small rise, or even a fall, would not by itself rule out the pair.

## What weighs most against each

- **JS 196 b.** The early observations matter too much for a precise 2027 prediction. My inner period is about 0.08 day shorter than the draft's, enough to change the predicted phase after a decade. The discovery team's half-to-half amplitude test failed. I get a smaller difference. The uncorrected colour test also failed in my extraction, but a known injected shift reproduced the colour dependence.
- **JS 196 c.** Slow changes in the star can make a single peak this strong surprisingly often. In the harshest test, 3,046 of 100,000 stars gave at least as strong a first peak somewhere. The compelling result is that the second peak is strong too, even when the inner orbit is removed. Some fits with more elongated orbits become unstable.
- **JS 142 b.** Sampling at night lets 1.01053 days mimic 76.3 days. Fitting the line shapes and seasonal offsets makes the gap smaller. There is also a weak 76-day variation in the strength of a second set of lines consistent with scattered sunlight. Removing affected nights leaves the signal. Keck cannot resolve the ambiguity. The original unrestricted spot test missed the team's 10% survey cutoff. I would call this a promising candidate.

## Independent measurements

I wrote lines.py from scratch without reading the other reduction. I used only local HARPS-N s1d files. Their programs were A27_TAC52, A27TAC_52 and GAPS. I found 71 exposures for JS 196 and 72 for JS 142. I excluded one JS 142 frame with zero reported signal to noise. Each remaining exposure is a different night. The draft's JS 196 table shares 69 nights with my series. It adds four early K6n nights for which I lack spectra, and omits two faint nights I kept. The comparisons below use relative speeds, in m/s.

I resampled 4120–6468 Å at constant velocity spacing, divided out slow continuum changes, masked broad lines and major atmospheric bands, and measured each exposure against the mean of the others. Each small wavelength interval gives a shift from the line slopes after removing changes in level and depth. I reduced the weight of outliers and estimated errors from the scatter between intervals. The median internal errors were 4.3 and 3.9 m/s. Relative to the team's second measurement, the scatter on shared dates was 5.2 and 3.4 m/s. Against their primary data it was 6.7 and 4.2 m/s, including changes of mask.

The fits use independent Kepler ellipses with one common zero per series, the baseline noise below and a free overall scatter. I used uniform local periods, amplitudes, mean longitudes, eccentricities below 0.75 and pericentre angles. These are intervals around the detected modes, not odds against other periods. The 48-chain differential evolution sampler gave consistent first and second retained means. See fitrv.py and fitrv.log.

| Quantity | JS 196 b | JS 196 c | JS 142 b |
|---|---:|---:|---:|
| Period, days, median and central 68% | 41.957 (41.905–42.011) | 113.59 (113.22–113.97) | 76.35 (76.17–76.54) |
| Half swing, m/s | 39.0 (35.3–42.7) | 37.5 (34.2–40.8) | 25.0 (22.6–27.8) |
| Eccentricity, median, 97.5th percentile | 0.09, 0.26 | 0.18, 0.36 | 0.12, 0.34 |
| Minimum mass, Jupiters | 0.60 ± 0.06 | 0.79 ± 0.07 | 0.49 ± 0.05 |

Mass errors here keep stellar masses fixed at 0.86 and 0.93 Suns. The spectra support the same three approximate orbits. The changes in amplitude with extraction matter for precision. My velocity scale recovered 96% of an injected shift overall on JS 196. The reported fits use the measured values as they stand. Residual scatter at the best fits was 17.5 and 12.9 m/s. Fits to strong and weak lines gave 40/43, 37/42 and 27/27 m/s respectively.

For circular signals at the draft periods, fitting both at once on JS 196, first versus second half gave 36.5 ± 4.6 versus 42.9 ± 5.0, 33.3 ± 3.9 versus 39.4 ± 4.6 and 22.6 ± 3.0 versus 25.3 ± 3.4 m/s. Phases changed by 0.063, 0.030 and 0.035 cycle. This is less consistent in phase for the inner planet than the draft reports. The estimates share fitted periods. Retaining only signal to noise at least 20 left 33.5, 32.8 and 23.4 m/s.

**Colour failure and calibration.** For JS 196, blue below 5000 Å minus red above 5350 Å showed variations of 9.1 ± 2.8 and 9.9 ± 2.3 m/s. I injected opposite shifts of 60 times cos(1.73 times exposure index) m/s into the wavelength sampling and repeated the complete extraction. The blue response was 0.816 and the red 1.085. Correcting by those factors left 3.0 ± 2.1 and 4.7 ± 2.5 m/s, or 2.7 ± 2.0 and 5.0 ± 2.3 for the brighter subset with its own factors. This is a diagnostic calibration after seeing the discrepancy, not an independent pass. JS 142's uncorrected difference was 2.2 ± 1.8. Deep minus weak lines gave 1.2 ± 2.0, 3.9 ± 1.9 and 0.3 ± 1.7. See checks.log, recovery.log and caltest.log.

**Second lines.** I correlated each night's difference spectrum with the stellar mean and separately compared the two stars' means after removing the primary profile, its derivatives and broadened forms. Between 15 and 95 km/s from the primary, the strongest static residuals were 1.30% and 0.31% of a similar star's line signal. Adding a 1% copy recovered 0.87–0.98% in the static test. The moving test recovered 0.65–0.97% when injecting in the correlation profile. Typical nightly noise was about 0.1%, worse on faint nights. The static 1.30% feature at +27.3 km/s is only 2.8 times the scatter across the search and depends on the template. I found no convincing second stellar spectrum. Very close, broad, faint or dissimilar lines can hide. These are sensitivity examples, not flux limits.

The three most significant moving residuals in each star fall within 2 km/s of the expected scattered sunlight track, including shared nights. For example, on BJD minus 2400000 near 57083.54 both show a peak near −50 km/s. I used Earth's velocity minus 34.5 km/s as an approximate track. I removed nights with a peak above 0.3% within 3 km/s of that track, Earth's correction above +19 km/s, or signal to noise below 12. The remaining 54 and 61 nights gave 34.2 ± 4.1, 32.5 ± 3.3 and 23.1 ± 2.4 m/s versus 35.6, 32.6 and 24.1 before cuts. The track strength itself showed a weak 76-day amplitude of 0.101 ± 0.037 percentage point. Line asymmetry correlated with the raw JS 142 speeds at −0.40, but its 76-day variation was only 1.4 ± 3.0 m/s. No width, asymmetry or depth variation at these periods exceeded two errors after removing mask medians. Fitting all three indicators, the sunlight track and seasonal offsets together left 36.7, 31.6 and 23.2 m/s. See blends.log, checks.log, extras.log.

Searching JS 142 out to 1.05 cycles a day gives the top three periods 76.38, 1.01050 and 0.98438 days. With ellipses, 76.315 and 1.010532 days give weighted squared errors 38.54 and 47.27. With circular fits and all nuisance terms the difference falls from 7.39 to 3.17. This wider search is a sensitivity check outside the declared simulation band.

## Keck

RULES.md and its hash predate measurement. I required at least three comparable precise epochs, a separate offset per setup and an orbit versus constant log likelihood ratio above 5 for support or below −5 for tension. No setup qualifies. I queried the [KOA TAP service](https://koa.ipac.caltech.edu/TAP/) separately by 30 arcsec cones and by both target and object fields with the EPIC, TIC, Gaia, JS numbers, KW 48 and OC107. I found no separate KW number for JS 142. No KPF or NIRSPEC matches. The first NIRSPEC name search timed out and succeeded on retry. HIRES had two name hits and three position hits. The generic reduced-data table missed these products. The public HIRES level-one lists returned them. Only public data were used. The queries, metadata and order files are here.

| HIRES exposure | Star and identification | Shift relative to my HARPS-N stack, m/s |
|---|---|---:|
| HI.20101202.39658 | JS 142, JS142 | −257 |
| HI.20101202.45748 | JS 196, KW48 | −295 |
| HI.20180204.44977 | JS 142, J08364003+20363 | −351 |

The last entry's object field says wideflat, but the target, 580-second exposure and stellar line correlations of 0.978–0.988 establish that it contains starlight. I used seven green orders per exposure, roughly 5200–5800 Å, converted the HARPS-N air scale to vacuum and matched broadened templates to the [MAKEE heliocentric spectra](https://astro.caltech.edu/~tb/makee/About.html). Order scatter was 43–63 m/s. The [archive warns that these are browse products](https://koa.ipac.caltech.edu/UserGuide/HIRES/extracted.html).

Direct JS 142 cross-correlation gives **−108 m/s** from 2010 to 2018, individual orders −178 to −62. The orbit predicts **−42** (central 68% −50 to −31). The different deckers B2 and B5 have different slit widths. The oxygen A band moved −30.261 km/s compared with an expected heliocentric correction change of −30.030 km/s. A zero point error of order 230 m/s could reverse the sign. I did not transfer this red-order correction to the green orders. JS 196 has one visit, with predicted orbital contribution −70 (−78 to −61) m/s relative to the systemic velocity. There is no common absolute zero for this comparison. Both checks are inconclusive. Details in hires.py, hires.log and tell.log.

## How often spots win

The two K2 campaigns give 9.43 and 9.08 days for JS 196, and 9.00 and 8.94 for JS 142 in corrected EVEREST flux. I used good-quality samples, rejected large excursions and scanned 1–25 days. Using the other flux column gives 9.43, 9.04, 9.10 and 8.90. See photo.log.

DESIGN.md fixes the velocity tests. I removed the fitted mean, scaled and decorrelated the measurements and searched sinusoids from 2 to 1500 days at six frequencies per peak. The score is the fraction of weighted variation removed. For two signals I added the best second projection of the residual without retuning the first. To test each planet separately I projected out the other period and its first harmonic in both real and artificial data. Thus these conditional tests assume the other period is given. They are not independent discoveries. Every simulation uses the actual dates and errors of my extraction. My statistic differs from the team's likelihood gain.

The baseline Gaussian model combines white noise of 10 m/s, rotation of 12 m/s split 65/35 in variance between the rotation and twice that frequency, a Gaussian decay over 24 days, and 5 m/s of slower variation decaying exponentially over 50 days. Periods are 9.30 and 8.95 days. Internal errors were multiplied by 1.25. Overall scale cancels. Stress values were 8, 18 and 15 m/s. I also generated individual dark regions with random latitudes, phases, sizes, lifetimes and slightly different rotation rates, limb darkening, loss of convective blueshift, season changes, and white and slow noise. Their combined rotating component had 9–24 m/s scatter. The harsher version extends lifetimes from 9–48 to 25–85 days, raises the convective term and increases the slow component from 4 to 13 m/s. This is a sensitivity model, not a reconstruction of each star's surface. See simu.py, batch.log, physical.py and phys.log.

| Test | JS 196 pair | b given c | c given b | JS 142 |
|---|---:|---:|---:|---:|
| Real baseline score | .768 | .663 | .684 | .643 |
| Baseline hits in 20,000 | 0 | 0 | 0 | 0 |
| Stress model, matched analysis, 20,000 | 0 | 0 | 0 | 0 |
| Stress data, baseline analysis, 20,000 | 0 | 0 | 0 | 1 |
| Evolving regions, 100,000 | 0 | 0 | 0 | 0 |
| Harsher regions, 100,000 | 1 | 1 | 2 | 8 |
| Harsher hits divided by trials, times 349 | 0.35% | 0.35% | 0.70% | 2.79% |
| One-sided 95% upper bound times 349 | 1.66% | 1.66% | 2.20% | 5.04% |

For zero hits the corresponding bounds are 5.23% at 20,000 and 1.05% at 100,000. I used exact binomial bounds. The multiplication is a survey allowance assuming comparable targets, not the probability a particular planet is false. The same first 20,000 JS 142 region draws were reused on extension. The first peak alone on JS 196 had 2, 1, 125, 4 and 3,046 hits in the five rows respectively. All-period searches favour slow noise when the analysis underestimates it. My models cannot exclude long-lived active longitudes, instrumental changes, other search choices or selection across noise models. The draft's 2/4,636 and 1/5,023 for JS 142 correspond to 15.1% and 6.95% by the same multiplication and should remain visible.

## Gravity and the spring prediction

I used REBOUND WHFast with a 0.86 solar mass star, two coplanar prograde planets in Jacobi coordinates at BJD 2457200, masses from each fit divided by sine of inclination, and planetary pericentres opposite the star's. No tides, relativity or external perturbers. Each run stopped at 100,000 years, a separation below one initial mutual Hill radius or a distance above 3 AU. The last is a disruption flag, not proof of escape to infinity. I sampled orbital elements and energy every 100 years.

| Orbits reaching 100,000 years without a stop | 90° | 60° | 30° |
|---|---:|---:|---:|
| 12 random draws from my fit, 1.75-day step | 11 | 11 | 8 |
| 8 additional draws matched to the draft velocities with gravity, 1.5-day step | 7 | 5 | 3 |

Some survivors have large changes of orbital size. Two runs in the table reached the endpoint despite changes above 10%. Repeating all six failures of the first group and five controls at 0.875 day preserved all four 30° failures, but the same unstable draw at 90° and 60° now reached the endpoint with very large changes. The controls survived. Exact disruption times are unreliable. There are viable fits at all three inclinations. This small sample does not measure survival odds over the cluster age. See stability.py, fine.py, dynstab.py and summary.log.

The change below is 24 April minus 22 February 2027, at 00 UTC, orbital contribution only. The few minutes from heliocentric or barycentric timing have little effect. Central intervals are in m/s.

| Data and noise | Median | 68% | 95% |
|---|---:|---:|---:|
| My spectra, baseline | +59 | −15 to +117 | −81 to +141 |
| My spectra, stronger slow noise | +40 | −41 to +108 | −112 to +137 |
| My 69 overlapping nights, baseline | +72 | −1 to +121 | −71 to +142 |
| Team template speeds, 69 nights | +96 | +21 to +142 | −58 to +163 |
| My spectra plus four K6n nights, separate offset | +92 | +35 to +126 | −28 to +145 |
| Team primary speeds without K6n | +115 | +59 to +144 | −9 to +159 |
| Team primary speeds, all 73, three offsets | +130 | +96 to +149 | +39 to +161 |
| Same 73 with 14 m/s white jitter only | +100 | +38 to +139 | −26 to +160 |

Adding independent 17 m/s scatter at each date to my baseline gives +57 with 95% range −90 to +158. The inner period moves from 41.957 to 42.020 days between extractions. About 100 cycles amplify the difference. The draft's +142 is plausible, but its narrow range is model dependent. Use several nights and additional phases.

I also tested mutual gravity. Simply starting osculating orbits from two fixed Kepler fits caused large phase errors (nforecast.log). This procedure does not match the original velocities well enough to use as a prediction. I adjusted periods and phases over the original dates for 300 draws per case, then propagated forward (dynamical.py, dyn.log). At 90° the likelihood-reweighted median was +55 for my data and +126 for the draft's, with 68% intervals −13 to +112 and +85 to +147. At 60° and 30° my medians were +56 and +54. Some trajectories encountered or escaped, and the draft's 60° weighting had only 11 effective draws. These are approximate checks with no change-of-variables correction or stability prior. A full gravitational refit would be needed for precise forecasts. See fitrv.log and forecasts.log for the ellipse fits.

## Prior work and search limits

I found no earlier published identification of these three orbits. I checked the EPIC, TIC, JS and KW names and combinations of Praesepe, HARPS-N, GAPS, radial velocities, theses and conference abstracts, including arXiv and indexed university and ADS results. The [2017 GAPS overview](https://arxiv.org/abs/1708.04166) mentions unnamed candidates. The [named two-planet system Pr 0211](https://arxiv.org/abs/1602.00009) is different. I checked the [K2 Praesepe candidate paper](https://arxiv.org/abs/1608.00459) and [ZEIT survey](https://arxiv.org/abs/1609.00726). The [NASA archive](https://exoplanetarchive.ipac.caltech.edu/TAP/) returned zero rows in both coordinate boxes for ps, k2pandc and toi. GitHub matches included [rotation data](https://github.com/RuthAngus/stardate/blob/ba6ecbdfdc0ab6429d22d026c09593f0a8cca0f6/paper/code/data/praesepe_douglas.csv) and observing lists, with no matching HARPS-N claim. A SIMBAD alias request returned a 404. I did not bypass it. Unindexed proceedings, private candidates or different aliases remain possible. No priority claim follows from this search.

## Shared nights and withheld seasons

As a final check, I matched 52 observations per star taken within 0.15 day of the other star (shared.py and shared.log). Pearson correlations were −0.073 for raw speeds and +0.098 for residuals after the fitted orbits. Rank correlations were −0.091 and +0.176. Neither star's predicted orbit correlated strongly with the other's residuals. Fitting the other star's residual as an extra nuisance term changed the three circular amplitudes from 35.95, 33.49 and 24.16 to 35.44, 32.91 and 23.95 m/s. A common nightly shift does not explain them.

I then withheld each of the five seasons in turn. I refitted circular periods on the other four seasons within 0.0003 cycle/day of the candidate frequencies, and compared the weighted prediction error with that after omitting each signal. Both JS 196 signals improved prediction in four seasons. In the first five nights the full model did slightly worse, with 21.0 m/s error versus 19.7 without b or 20.5 without c. In the last 23 nights it gave 16.7 versus 33.1 or 35.2. JS 142 improved in all five seasons, including 15.1 versus 25.7 on the last 26 nights. The candidate frequencies were known beforehand, so this is an internal check, not a blind forecast.
