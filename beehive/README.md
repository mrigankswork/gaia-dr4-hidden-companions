# Giant planets in the Beehive cluster: two at the star JS 196, and a candidate at JS 142

The Beehive (Praesepe, M44) is a cluster of about a thousand stars born together some 650 million years ago, about 600 light-years away. Planets in clusters are valuable because their age is known. Only three giant planets have been found there from the speeds of their stars, as far as we know: one at Pr0201 and two at Pr0211.

We searched the public archive of the HARPS-N spectrograph, 349 stars with at least 20 nights. Two Beehive stars stand out.

![Three orbits with the speeds as measured, each planet measured five ways, and made-up stars with spots only](beehive.png)

| | JS 196 b | JS 196 c | JS 142 b |
|---|---|---|---|
| One orbit (days) | **42.04** (42.01 to 42.06) | **113.8** (113.5 to 114.1) | **76.3** (76.1 to 76.5) |
| Smallest possible weight (Jupiters) | **0.69** (0.64 to 0.74) | **0.83** (0.77 to 0.89) | **0.50** (0.44 to 0.56) |
| Swing of the star (m/s) | 46 (42 to 49) | 40 (37 to 42) | 26 (23 to 29) |
| Shape of the orbit (0 is round) | below 0.30 | below 0.33 | below 0.34 |
| Distance from the star (Sun to Earth = 1) | 0.23 | 0.44 | 0.34 |
| Largest possible weight from Gaia (Jupiters) | 24 | 10 | 22 |
| The same, measured again by a second AI model | 0.60 ± 0.06 | 0.79 ± 0.07 | 0.49 ± 0.05 |
| **How sure we are** | **strong** | **strong** | **candidate, not settled** |

Ranges are 68%. Limits are 95% (shape) and 99.7% (Gaia). We used 0.86 ± 0.05 Suns for JS 196 and 0.93 ± 0.05 for JS 142, our own estimates from Gaia's brightness and colour. With round orbits, JS 196 b comes out slightly lighter (0.58 to 0.64). The weight of JS 196 b is the least certain number here: between 0.6 and 0.7 depending on how the speeds are measured.

## How we know
Young stars have big spots, and spots can fake a planet. So most of our tests are about spots.

**1. Made-up stars with spots and no planet.** The Kepler telescope watched both stars. Their brightness shows that they turn once in 9.4 days (JS 196) and 8.9 days (JS 142). We made thousands of sets of speeds with spots that turn at that pace, for the same nights, and searched them exactly like the real ones.
- JS 196: none of 4,722 made-up sets came near the real score (42.5, best made-up set 28.4).
- JS 142: one of 5,023 reached the real score of 18.6.

**2. Same strength, same timing, years apart.** We split the nights of each star in two halves.

| Swing (m/s) | JS 196 b | JS 196 c | JS 142 b |
|---|---|---|---|
| First half | 29 ± 5 | 31 ± 5 | 23 ± 4 |
| Second half | 48 ± 4 | 44 ± 4 | 25 ± 4 |
| Blue light | 39 ± 5 | 38 ± 4 | 25 ± 3 |
| Green light | 33 ± 7 | 36 ± 7 | 23 ± 2 |
| Red light | 37 ± 4 | 37 ± 5 | 24 ± 2 |

The timing of each planet agrees between the halves within 3% of an orbit (6% for JS 196 b in the second AI model's speeds). Spots usually look different in different colours, and they do not keep time for four years.

**3. A second way to measure the speeds.** The observatory compares each spectrum with a list of lines. We also compared each spectrum with the star's own average, without any list. The planets are the same: 41 ± 3, 40 ± 2 and 27 ± 3 m/s.

**4. The star itself is quiet at these periods.** The width, lopsidedness and depth of the lines and the light of hydrogen, calcium and sodium show nothing there.

**5. Not the Moon, not one season, not one bad night.** The Beehive lies on the Moon's path. Without the nights near a bright Moon, all three signals stay. They also stay when we leave out any season or any single night.

**6. Not heavy objects seen from above.** Gaia's positions of both stars show no wobble. That rules out stars and heavy brown dwarfs.

**7. The search finds what it should.** Blind, it also found the known planet of Pr0201 in the same cluster and dozens of known planets elsewhere.

**8. A blind check.** A second AI model (Gemini 4 Neon) got the speeds of five stars without names. Two of them were made up, and one was a real cluster star without a known signal. It knew that some were made up, but not which. From the speeds alone it called JS 142 "one planet, 76.4 days" and JS 196 "two planets, 42.04 and 113.85 days". It called both made-up stars "no planet" and left the last one undecided, later "no planet". In 500 made-up sets of its own per star, none reached JS 142 b or JS 196 b, and 2 reached JS 196 c in its strictest count. [Its report](blind-check.md) also gives its strongest argument against each planet.

**9. An attack by another AI model.** GPT-6.3 Astra was asked to break the result. It wrote its own program to measure the speeds from the spectra and found the same three orbits: 42.0, 113.6 and 76.4 days, with swings of 39 ± 4, 38 ± 3 and 25 ± 3 m/s. It also built made-up stars with dark spots that grow, drift and fade. None of 100,000 matched the pair at JS 196 and none matched JS 142. With very large, long-lived spots it was 1 and 8 of 100,000. Its verdict: both planets of JS 196 hold, JS 142 b is **unsure**. [Its report](red-team.md) lists everything it found against us.

## What is not settled
- **No astronomer has reviewed this.**
- **One telescope only.** The Keck archive has one public night of JS 196 (2010) and two of JS 142 (2010 and 2018). They are too few and too rough to test the orbits. New speeds from any other telescope would be the real proof.
- **JS 142 b is weaker.** One in 5,023 is small, but we searched 349 stars, so the chance that spots somewhere fake such a signal is about 7%. In a first version, where the spots could turn at any pace, it was 2 in 4,636, or 15%. That missed the limit of 10% we had set. The version with Kepler's rotation was written down after that, before it was run. Both are in [rules/](rules/).
- **JS 142 b could have a mirror image.** An orbit of 1.011 days fits almost as well (about 7 to 1 against it, and less than that when the line shapes are fitted too). Planets of this weight so close to a star are extremely rare, but the speeds alone cannot decide. Some JS 142 spectra also contain a little scattered sunlight, whose strength varies weakly with the same 76 days. The signal stays when those nights are left out. For these reasons we call JS 142 b a candidate.
- **JS 196 b swings more in the second half** (48 ± 4) than in the first (29 ± 5). That is 2.8 errors and missed our limit of 2.5. Spots, or the shape of the orbit, may explain it.
- **The two planets of JS 196 pull at each other.** We ran the pair forward in time from orbits that fit the speeds, seen edge-on. 83% last 10,000 years and about half last 100,000 years. Of twelve good fits with rounder orbits, eight lasted the full million years we ran. So the pair can survive, and the orbits that last fit the speeds just as well and give nearly the same weights (0.66 and 0.82 Jupiters for the roundest fifth). Orbits fitted to the second AI model's own speeds are rounder, and 11 of 12 of them last 100,000 years. But the more oval orbits in our ranges are probably not the real ones, and the cluster is 650 million years old, far longer than we ran. We did this check last, without a rule written down before.
- **The team that took the spectra may know.** In 2017 the GAPS team wrote that "a number of planet candidates has been identified" in their survey and that some needed more data ([arXiv:1708.04166](https://arxiv.org/abs/1708.04166)). They named no stars. We found no publication on these two.
- Neither star dims in the Kepler data when a planet could cross, so none of these orbits seems to be seen exactly edge-on. The true weights are somewhat larger than the smallest ones.
- AI models working on the same data are not independent confirmation.

## How to check it this spring
**About 25 nights between February and May 2027, with any good spectrograph, should settle JS 196.** The star's speed should move by about 150 m/s between its highest and lowest point in those months. All 15 fits we tried, with three ways to measure the speeds and different noise, give 138 to 158 m/s (95% ranges: 112 to 188).

Size alone is not enough, because big spots can also move this star a lot. So the test is this: hold the two orbits at 42.0 and 113.8 days, leave their timing free, and see whether both come back. We tried that on made-up stars with 25 nights. Stars with the two planets stood out clearly from stars with spots only in 97 of 100 cases. With 15 nights it was 76 of 100. If 25 good nights do not show both orbits, we are most likely wrong. The star has visual magnitude 12.3 and is well placed in the evening.

**Corrected on 2 January 2027.** The first version of this page said that JS 196 should speed up by 114 to 157 m/s between 22 February and 24 April 2027, and that we are wrong if it does not. That was too confident. Ten years after the last night, a tiny error in the 42-day orbit shifts its timing by days. Other fair ways to fit the same nights give anything from a small fall to a rise of 140 m/s for those two dates. A second AI model found this.

For JS 142 the timing in 2027 is too uncertain for a forecast.

## Who did what before us
- **The spectra** were taken by the GAPS team with HARPS-N at the Telescopio Nazionale Galileo between 2013 and 2017, in a survey of open clusters led by Luca Malavolta. Their paper on Pr0211 ([arXiv:1602.00009](https://arxiv.org/abs/1602.00009)) describes the survey.
- **The first planets in the Beehive**, Pr0201 b and Pr0211 b: Quinn et al. 2012 ([arXiv:1207.0818](https://arxiv.org/abs/1207.0818)). Pr0211 c: Malavolta et al. 2016. Small planets that cross stars of the cluster were found with Kepler.
- **What is new here, as far as we can find:** the three signals, their tests and the forecast.

## Names
JS 196 is also KW 48, EPIC 211958260, TIC 307678358 and Gaia DR3 664283526315590656. JS 142 is also EPIC 212021375, TIC 195191757 and Gaia DR3 664600804138934400.

## Files
`recheck.py` recomputes the main numbers from `data/` in about ten seconds ([output.txt](output.txt)). `data/` has the nightly speeds from both methods, the line shapes, the speeds by colour and every result of the made-up sets. `code/` has the scripts as we ran them. They need the public files of the TNG archive. `rules/` has the tests as we wrote them down before running them. `PLAN.sha256` has the fingerprints of earlier versions of that file. The times in there are our own. Nobody outside has confirmed them.

Data: HARPS-N at the Telescopio Nazionale Galileo (INAF, public archive), Kepler/K2 (EVEREST light curves, MAST), ESA Gaia DR4. This work was done by Mrigank with AI models: Claude Opus 5.6 (search, measurement, tests, text), Gemini 4 Neon (blind check) and GPT-6.3 Astra (attack).
