# Five TESS planet candidates weighed with public HARPS spectra

1 January 2027. No professional astronomer has checked this yet.

These five objects are on the public TESS list as unconfirmed planet candidates. We found no published mass for any of them. The European Southern Observatory's archive holds public HARPS spectra of all five stars, and each star moves in step with the dips seen by TESS. That gives a mass for each object, and all five are light enough to be planets. One star, TOI-2673, also shows a second signal that was not known before, as far as we can tell.

![Velocity of each star, folded on the orbit](../figures/weighed.png)

| candidate | period (days) | swing of the star K (m/s) | mass (Earths) | radius (Earths) | density (g/cm³) | HARPS spectra |
|---|---|---|---|---|---|---|
| TOI-1943.01 | 1.7426 | 8.6 ± 0.5 | **15.5** (14.2 to 16.9) | 3.28 ± 0.17 | 2.4 (2.0 to 2.9) | 29 |
| TOI-2673.01 | 1.9127 | 7.6 ± 0.6 | **14.5** (13.2 to 15.9) | 2.32 ± 0.10 | 6.4 (5.4 to 7.5) | 86 |
| TOI-2673, second signal | 10.863 ± 0.013 | 7.1 ± 0.6 | **at least 24.1 ± 2.4** | no dip seen | | 86 |
| TOI-2357.01 | 7.0925 | 16.4 ± 1.5 | **58** (52 to 64) | 12.9 ± 0.5 | 0.15 (0.13 to 0.18) | 30 |
| TOI-2526.01 | 8.0114 | 27.5 ± 2.5 | **87** (77 to 97) | 11.87 ± 0.58 | 0.28 (0.24 to 0.34) | 17 |
| TOI-3185.01 | 3.5601 | 95.4 ± 4.3 | **300** (279 to 321) | 17.6 ± 0.6 | 0.30 (0.27 to 0.35) | 24 |

**Corrected on 1 January 2027:** the radii and densities of TOI-2357.01 and TOI-3185.01. They were 11.95 and 15.4 Earths. Avi Agola measured larger values, and our own check agrees. The masses did not change. See [size-check/](../size-check/).

For scale, Neptune weighs 17 Earths, Saturn 95 and Jupiter 318. Water has a density of 1 g/cm³.

- **TOI-1943.01** is close to Neptune's mass and orbits in 42 hours. Planets of this size are rare so close to a star. NASA's archive lists 14 planets with a measured mass, a period below 2 days and a size of 2.7 to 5 Earths.
- **TOI-2673.01** is dense for its size: rock, or rock with a thin layer of gas or water. In NASA's archive, no planet of 2.0 to 2.7 Earth radii with a measured mass above 10.5 Earths has a period this short. The nearest is K2-370 b at 2.14 days.
- **TOI-2673's second signal** is most likely a second planet that does not cross the star. It is weaker evidence than the others, because no dip marks its period.
- **TOI-2357.01** has a density of about a seventh of water's. The public notes said that its real period could be twice as long. The velocities settle this: 14.18 days fits hardly better than a steady star (score 4, against 51 for 7.09 days).
- **TOI-2526.01** is a little lighter than Saturn and larger than it.
- **TOI-3185.01** is a hot planet of about Jupiter's mass.

## Why these five

They come from a survey of 100 TESS candidates that is still running. We picked them after seeing the results so far, because they have the clearest signals among the stars without a published mass. The whole list, including the stars where nothing was found, will follow when the survey is complete.

## How it was measured

1. Each spectrum is compared with the average of all spectra of the same star (`survey/template.py`). This gives the star's velocity to 1 to 15 m/s, depending on the star.
2. The period and the dip time are fixed to the TESS values. The velocities can only choose the size of the swing and the shape of the orbit (`survey/fit.py`).
3. The rule for a detection was posted on 31 December 2026 before we downloaded these spectra ([test3/RULES.md](../test3/RULES.md), question 2): K at least 5 times its error, and at most 1 in 1,000 wrong periods fitting as well.
4. We made one change after posting, when we had seen results for four other stars only. The posted code compares each spectrum with a line list. That fails on red dwarfs, so the comparison with the star's own average became the main method. A detection now has to agree with the line-list method too.

## Checks

| check | TOI-1943 | TOI-2673 | TOI-2357 | TOI-2526 | TOI-3185 |
|---|---|---|---|---|---|
| wrong periods that fit as well (10,000 tried) | 0 | 0 | 0 | 0 | 0 |
| K from the line-list method (m/s) | 9.5 ± 0.6 | 8.6 ± 1.1 | 17.8 ± 1.9 | 26.2 ± 3.4 | 96.7 ± 7.3 |
| best period when TESS is ignored (`survey/vet.py`) | same as TESS | same as TESS | same as TESS | 0.888 d, a one-day alias; 8.01 d is next | same as TESS |
| dip time from the velocities alone agrees with TESS (within 1.7σ) | yes | yes | yes | yes | yes |
| line shape or width follows the velocity | no | no | no | no | no |
| K from a second AI model, blind, periods not given (m/s) | 9.1 ± 0.6 | 8.3 ± 0.7 | 18.4 ± 1.6 | 25.5 ± 2.3 (at the alias) | 93.7 ± 4.9 |

The second AI model (GPT) got the spectra without periods, dip times or our numbers, and wrote its own code. It found the TESS period on its own for four stars, and the 10.86 day signal of TOI-2673 (10.857 ± 0.014 days, K = 7.4 ± 0.7 m/s). For TOI-2526 it called the period doubtful, because 17 spectra taken at nearly the same hour of the night cannot tell 8.01 days from 0.888 days. The TESS dips can. Two AI models agreeing is not the same as a check by an astronomer.

**The same code on planets with published masses.** K in m/s, ours first, published second: TOI-883 11.6 ± 0.8 (11.9), TOI-899 17.7 ± 1.8 (18.7), TOI-2494 26.9 ± 2.7 (28), TOI-3493 2.8 ± 0.4 (2.8), TOI-1117 4.3 ± 0.9 (4.5), TOI-1036 11.7 ± 1.3 (11.3). Two weaker signals did not pass our rule and came out too large: TOI-4409 10.2 ± 2.5 (2.5) and TOI-713 c 5.1 ± 1.5 (1.6). So a non-detection's K should not be used as a measurement.

## What could be wrong

- **Most of the radii are not ours.** For TOI-2357.01 and TOI-3185.01 they come from fits of the TESS dips ([size-check/](../size-check/)). The others are the public TESS values, rescaled to the star sizes in `stars.csv`. Avi Agola also checked TOI-2526.01, and its size held up (12.0 Earths). TOI-1943.01 and TOI-2673.01 have not been checked this way and could be a little wider than listed. The star masses and sizes come from the TESS Input Catalog and Gaia, with errors wide enough to cover both.
- **TOI-2673 has a companion star 1.06″ away**, about 25 to 45 times fainter, and its light enters the HARPS fibre. If the signal came from that redder star, it would be about twice as strong in the red half of the spectra as in the blue half. It is equal: 8.1 ± 1.1 m/s in blue and 8.5 ± 1.1 in red. We have not shown which of the two stars has the dips.
- **TOI-2673's second signal** has a one-day alias at 1.098 days, and slow changes on the star could imitate a planet. It does not appear in the line width, the line shape or the depth of the lines. TESS covered about 11 of the expected crossings and shows no dip deeper than about 60 parts per million (`toi2673_dips.py`).
- **TOI-3185's star** is 1.9 to 2.3 Suns wide depending on the catalogue. We now use 2.20 ± 0.06, from the Gaia DR4 distance (641 parsecs). [A 2026 study of planets around subgiant stars](https://arxiv.org/abs/2609.37517) gives the planet a radius of 12.4 (11.9 to 13.5) Earths. That would need a star only about 1.55 Suns wide, which does not fit this distance. It gives no mass.
- **TOI-1943** has a companion star 3.6″ away, too far to enter the fibre.
- **The search for earlier results was done by an AI**: NASA Exoplanet Archive, ExoFOP, arXiv, OpenAlex, Zenodo, GitHub and Skydex, all on 1 January 2027. A paper could have been missed. If you know of one, please open an issue.

## Credit

The spectra were proposed and taken by professional teams, and they may well have better masses in preparation. We only used the public archive.

| star | ESO programmes | teams named in the archive |
|---|---|---|
| TOI-1943 | 106.21TJ.001 | Gandolfi (KESPRINT) |
| TOI-2673 | 106.21TJ.001, 106.21TJ.008, 1102.C-0923(C) | Gandolfi (KESPRINT) |
| TOI-2357 | 110.2460.001, 112.25YE.001 | Psaridi, Bouchy, Lendl |
| TOI-2526 | 105.20GX.001, 108.22A8.001 | Brahm (WINE) |
| TOI-3185 | 094.C-0428(A), 108.22LR.001, 112.25YE.001 | Brahm (HATSouth), Psaridi |

Based on observations collected at the European Southern Observatory under the programmes above. The candidates were found by NASA's TESS mission. TOI-2526.01 was also listed by R. Brahm and given a high planet probability by [Lafarga et al. (2026)](https://arxiv.org/abs/2603.22597). TOI-2357.01 was also listed by Montalto and in the DTARPS catalogue, and ExoFOP carries a WASP ephemeris by C. Hellier. Companion stars and star sizes: Gaia and ExoFOP.

## Run it

```
python3 weighed/masses.py     # all numbers in the first table (about 1 minute)
python3 weighed/figure.py     # the figure
python3 survey/vet.py weighed/velocities.csv weighed/stars.csv TOI1943.01   # best period without TESS, dip phase, halves
python3 weighed/toi2673_dips.py   # downloads TESS data and looks for a dip at 10.86 days
```

Run them from the repository root. `velocities.csv` has every spectrum with its ESO file name, both velocities, line width and line asymmetry. `velocities_blind_second.csv` has the second model's velocities, `stars.csv` the inputs and `results.csv` the results.
