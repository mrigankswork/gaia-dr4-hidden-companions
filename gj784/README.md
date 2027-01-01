# GJ 784 b: a 2019 planet candidate, put through new tests

2 January 2027, updated the same day with our own measurement of the CRIRES+ spectra. No astronomer has checked this yet. We are not astronomers; the analysis was done with AI models.

GJ 784 (HD 191849) is a red dwarf 20 light years away. In 2019 [Tuomi and colleagues](https://arxiv.org/abs/1906.04644) listed a possible planet with a 6.66-day orbit around it. NASA's planet list does not include it, and we found no later paper that supports or rejects it.

We asked four questions. Each rule was written down before we measured the result. **The candidate passed two tests and failed none. Two questions stay undecided.** The infrared question first leaned against the planet. We then measured the spectra ourselves, and now it leans towards the planet but falls just short of our rule. So GJ 784 b is a well supported candidate, and **it is still not proven**.

| Test | Rule written | Result |
|---|---|---|
| Does the star move on time in 31 unused ESPRESSO nights? | before opening them | **Passed.** Swing 4.2 ± 1.4 m/s (5.2 predicted). 8 of 2,000 random periods do as well. |
| Does Gaia show the spin that star spots would need, 19.98 days? | [posted here first](PREDICTION.md) | **Passed.** Gaia shows 21.15 days instead. Only 3 of 2,000 shuffled series look as strong. |
| Is the swing the same size at 2.2 micrometres (CRIRES+)? First try: points read off a published figure | [posted here first](PREDICTION.md) | **Undecided, leaning against.** 1.0 ± 1.4 m/s, where a planet should give 4.9. |
| The same question, with our own measurement of the spectra | [posted here first](PREDICTION-2.md) | **Undecided, just short of a pass.** 3.4 ± 1.2 m/s. That is 2.9 times its error, and the rule asks for 3. |
| Does TESS see spots at 6.66 days? | before measuring it | **Undecided.** NASA's cleaning can remove such a signal. |

![Velocity of GJ 784 over one orbit, and the swing in each data set](../figures/gj784.png)

Left: the star's speed over one orbit, from HARPS, ESPRESSO and NIRPS. Right: the swing in each data set. The grey band is the value from the first five. The two CRIRES+ values come mostly from the same spectra.

## The candidate

| | |
|---|---|
| Orbit | 6.65855 ± 0.00036 days |
| Swing of the star | 4.94 ± 0.68 m/s |
| Mass | at least 10.3 ± 1.4 Earths, if it is a planet |
| Distance from its star | 0.058 times the Earth–Sun distance |
| Data | 162 nightly velocities from 119 nights, 2004 to 2024 (HARPS, ESPRESSO, NIRPS) |

The 2019 study had 72 nights. Eighty of our 119 nights were not in it. These numbers leave out CRIRES+. A simple average with our CRIRES+ value gives 4.6 ± 0.6 m/s and at least 9.7 ± 1.2 Earths.

## The tests posted in advance

We pushed [PREDICTION.md](PREDICTION.md) to this repository (commit `d69b327`) before opening either data set.

**Gaia brightness.** The signal could come from star spots if the star turned once in three planet orbits, 19.98 days. Gaia DR4 watched the star on 37 visits from 2014 to 2019. Its brightness changes every 21.15 days, by 3.5 ± 0.5 parts per thousand. That explains half of all the changes. At 19.98 days there is nothing clear (0.7 ± 0.8). Older ground-based ASAS data had hinted at the same spin, 21.18 days, as the 2019 team noted. We searched 13 stars of similar brightness in the same part of the sky, and none shows a significant period, so a Gaia fault is unlikely.

![Gaia brightness of GJ 784](../figures/gj784_spin.png)

Our posted rule counted this result for the planet. That rule was generous. It removes the simplest spot explanation, not all of them: a band of spots at another latitude could turn 6% faster than the rest.

**CRIRES+ velocities from the published figure.** A planet moves the star by the same amount in every colour. Spots should do so less at 2.2 micrometres. CRIRES+ measured the star on 32 nights from 2021 to 2023 ([Köhler et al. 2025](https://arxiv.org/abs/2505.08315)). Along the predicted curve it gives 1.0 ± 1.4 m/s. By our rule that is undecided, because it is neither a detection nor low enough to fail. But a full-size swing is about 10 to 14 times less likely than half of it. Without the busiest night the swing is 2.0 ± 1.3, and with equal weights it is 2.4 ± 1.2.

These velocities were published only as a figure. We had planned to read a vector drawing, but the figure is an image, so we read the points from its pixels. Thirty-five points from one night lie on top of each other. We got their average from the fact that the plotted points average to zero. That one night lowered the result more than any other.

**CRIRES+ velocities from the spectra.** So we measured the velocities ourselves. We posted [PREDICTION-2.md](PREDICTION-2.md) before downloading a spectrum, then froze the code and the velocities in public (commit `285a930`) before comparing them with the predicted curve. The archive has 39 nights with the gas cell, and 11 of them are in no paper that we know of.

![Our CRIRES+ velocities against the posted curve](../figures/gj784_crires.png)

- **All 39 nights:** 3.4 ± 1.2 m/s along the predicted curve. Only 6 of 2,000 random curves give as much. By our rule this is **undecided**, because we had asked for 3 times the error and got 2.9.
- **The 11 new nights alone:** 5.9 ± 3.1 m/s, also undecided. We had expected this to be too weak to decide.
- **Colour does not settle it.** The swing at 2.2 micrometres is 0.7 ± 0.3 of the combined HARPS, ESPRESSO and NIRPS swing. That fits a planet, which should give 1. It also fits spots at half strength.

**A slip we found after the freeze.** The second AI model checked the code and found that our correction for the Earth's motion left out a small term, at most 2.5 m/s. With it put right, the 39 nights give 3.5 ± 1.3 m/s and the 11 new ones 5.9 ± 3.3. Both are still undecided. The frozen numbers stay as the official result, and the checks below use the corrected ones. None of these checks was in the posted rules.

- **Timing:** with the timing left free, the swing is 3.6 ± 1.3 m/s and its peak lies 2 ± 20 degrees from the predicted place.
- **Settings:** we tried six settings before opening the curve and chose one on internal agreement alone. The six give 3.5 to 4.6 m/s. One of the other five would have passed. We keep the one we had chosen.
- **Spectra without the gas cell:** 41 of them give 5.5 ± 2.6 m/s, with lines of our own air as the ruler.
- **Four nights that only the figure has** (June and August 2021) are not in the archive list we used. Adding them as read from the figure lowers the swing to 2.6 ± 1.2 m/s.

[crires/](crires/) has the code, the velocities and the checks made before the curve was opened.

## Planet or spots?

We compared two models, with all the velocities: spots alone, and spots plus a planet. We assumed that spots are half as strong for CRIRES+. The ranges come from three noise models.

| Spin of the star | Odds for adding a planet, with our 39 CRIRES+ nights | The same, plus the four nights from the figure |
|---|---|---|
| 21.15 days, as Gaia measures | 130,000 to 1 or more | 13,000 to 1 or more |
| exactly 19.98 days, with spots that keep their place for decades | 50 to 1 or more | 6 to 1 or more |

These odds were 2,500 to 1 and 3 to 1 at their lowest when we used only the figure. They do not count the chance that the best of 57 candidates looks better than it is. A second AI model used a harsher noise setting for the 19.98-day case before any CRIRES+ data, and got nearly even odds.

## What would settle it

- The 33 Magellan (PFS) nights of the 2019 study, which we could not find in public.
- More CRIRES+ nights. About 20 more would bring the error down from 1.2 to 1.0 m/s.
- About a month of nightly spectra, with brightness measured at the same time.
- A check by an astronomer.

## The other 56 candidates

The 2019 paper listed 118 candidates. We tested 57 of them, GJ 784 b included, with data that study did not use. The rules are in [rules/](rules/), and every row is in [57_candidates.csv](57_candidates.csv).

- **28 are on NASA's planet list.** We found 18 of them and could not tell for 10. The test wrongly rejected none.
- **29 are not.** Seven signals are there, 11 are missing and 11 are unclear.

![The 18 unconfirmed candidates with a clear answer](../figures/gj784_57.png)

- **Missing** means that the claimed swing fits the new data worse than no signal at all: GJ 251 b and c, GJ 406 c, GJ 411 (9.87 days), GJ 514 (15.0), GJ 581 (66.8), GJ 49 (17.3), GJ 555 (450), GJ 725 B (91), GJ 846 (22.6) and GJ 3325 (12.9). Other teams had already contradicted the claims for GJ 251, 406, 411, 514 and 581. The result for GJ 514 depends on the period error, and the test of GJ 251 c is weak.
- **A signal that is there need not be a planet.** AD Leo (GJ 388), GJ 4303 and GJ 880 most likely repeat because of the stars themselves. GJ 361 could be either. GJ 179 c gets weak once all data are joined.
- **GJ 300 b** (8.33 days) is another promising candidate. A [2025 HARPS paper](https://arxiv.org/abs/2502.06513) also lists it.

## What was not blind, and other limits

- The rules for ESPRESSO, TESS and the 57 candidates were kept on our computer, so their dates cannot be checked from outside. Only PREDICTION.md and PREDICTION-2.md were public first.
- We had seen some of the 57 stars before. GJ 784 stood out among them, and the best of many can look better than it is.
- The star is active. Its velocities scatter by about 5 m/s beyond the measurement errors.
- No dip in TESS, so the size and the true mass are unknown.
- The second AI model (GPT-6.3) searched the data without being told the star or the answer, and found the same period. Its own verdict was undecided at first. It then repeated the posted tests with its own code, and measured one piece of the CRIRES+ spectra in its own way. Its reports are in [check/](check/). Two AI models agreeing on the same data is not independent confirmation.

## Check it yourself

```
python3 gj784/fit.py     # a few seconds; needs numpy and pandas
```

It prints every number above except the odds, the TESS test, and the extra checks on CRIRES+ (`crires/crv_fix.py` and `crires/crv_more.py`). `output.txt` is our output. `nights.csv` has the velocities, `crires_points.csv` the points read from the figure, `gaia_visits.csv` and `gaia_comparison_stars.csv` the brightness.

## Credits

The candidate was found by Tuomi, Jones, Butler and colleagues. Spectra: the HARPS, NIRPS, ESPRESSO and CRIRES+ teams, from the ESO archive, with reprocessed HARPS velocities from the HARPS-RVBank. Published CRIRES+ velocities: Köhler et al. 2025. Our CRIRES+ measurement uses the gas-cell and air reference files of [viper](https://github.com/mzechmeister/viper). The 57-candidate test uses CARMENES velocities (Ribas et al. 2023). Brightness: ESA Gaia DR4, ASAS, NASA TESS.

Based on observations collected at the European Southern Observatory under ESO programmes 072.C-0488, 183.C-0972, 085.C-0019, 087.C-0831, 089.C-0732, 091.C-0034, 111.251P, 112.25NZ, 1102.C-0744, 1104.C-0350, 108.2254, 60.A-9051, 108.22CH, 109.23FA, 110.2447, 111.24SC and 112.25VY. This work has made use of data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC).
