# HD 22946: two planets weighed, and a hint for the third

1 January 2027. No professional astronomer has checked this yet. We are not astronomers; the analysis was done with AI models.

HD 22946 (TOI-411, TIC 100990000) is a bright, Sun-like star with three known planets that cross it. Until now only upper limits on their weights had been published, as far as we can find. Public spectra from the ESPRESSO instrument, 104 nights in all, now give **6.6 ± 1.0 Earths for planet c and 13.1 ± 1.7 Earths for planet d**. For planet b there is only a hint, 3.4 ± 0.8.

![How hard each planet pulls on its star](../figures/hd22946.png)

| | Swing of the star K (m/s) | Mass (Earths) | Strength | Radius (Earths) | Density (g/cm³) | Limit published before (Earths) |
|---|---|---|---|---|---|---|
| b, 4.04 days | 1.27 ± 0.31 | 3.4 ± 0.8, **hint only** | 4.2σ | 1.362 ± 0.040 | 7.3 (5.5 to 9.3) | 13.7 |
| **c**, 9.57 days | 1.88 ± 0.28 | **6.6 ± 1.0** | 6.7σ | 2.328 ± 0.039 | 2.9 (2.4 to 3.4) | 9.7 |
| **d**, 47.4 days | 2.18 ± 0.29 | **13.1 ± 1.7** | 7.6σ | 2.607 ± 0.060 | 4.1 (3.5 to 4.7) | 26.6 |

Orbits, radii and the earlier limits are from [Garai et al. 2023](https://arxiv.org/abs/2306.04468).

Planets c and d are too light for their size to be bare rock. Each needs a lighter layer, such as gas or a lot of water. Planet d is the more interesting one: a planet this small, weighed on an orbit as long as 47 days, around a star bright enough to study further.

## What is new, and what is not

- **Not new:** the planets, their sizes and their orbits (Cacciapuoti et al. 2022, Garai et al. 2023), and the spectra. Garai et al. used the first 14 spectra for the limits in the table, and estimated that 48 more would be needed to measure the masses they expected.
- **New, as far as we can find:** masses for c and d. We used 106 public spectra, 92 of them newer than that paper's.
- **Others may be ahead of us.** The spectra were taken by two teams: V. Van Eylen (programme 0102.C-0456) and the ESPRESSO guaranteed-time team led by F. Pepe (1104.C-0350, 108.2254, 110.24CD). They may have their own masses in preparation.

We searched on 1 January 2027: arXiv, the papers citing both earlier studies, NASA's archive, ExoFOP, Zenodo, GitHub, Skydex, Edward Roske's public list and the web. A second AI model searched separately and found nothing either. Unpublished theses and papers under review cannot be searched.

## How it was measured

The rules were written before any velocity was fitted ([RULES.md](RULES.md), SHA-256 `faf4cc0dbdc7cc0d589f6e415543624f18b8c93adbd8164d6247e8e20773bf0b`, kept on our computer until now). They cover a survey of many stars, and this one is its best case. Periods and transit times are fixed to the TESS values, so the velocities can only choose the size of each swing. A mass counts as measured if K is at least 5 times its error. Planet b does not pass.

## Checks

| Check | b | c | d |
|---|---|---|---|
| Official velocities, K in m/s | 1.27 ± 0.31 | 1.88 ± 0.28 | 2.18 ± 0.29 |
| Velocities in ESO's own files | 1.21 ± 0.32 | 1.86 ± 0.29 | 2.16 ± 0.30 |
| Our own velocities from the spectra | 1.27 ± 0.33 | 1.78 ± 0.31 | 2.29 ± 0.31 |
| With a model of star spots | 1.27 ± 0.30 | 1.89 ± 0.29 | 2.19 ± 0.29 |
| First half of the nights | 1.11 ± 0.41 | 1.75 ± 0.38 | 2.14 ± 0.39 |
| Second half | 1.42 ± 0.50 | 2.06 ± 0.46 | 2.25 ± 0.51 |
| Wrong orbits that fit as well, of 20,000 | 0 | 0 | 0 |
| **Second AI model, blind** (Earths) | 3.4 to 4.0 | 6.5 to 7.2 | 12.4 to 13.6 |

The second model (GPT-6.3) got the same velocities, wrote its own rules and code, and did not see our numbers. Its report is in [blind/](blind/). Two AI models agreeing on the same data is not independent confirmation.

**Without the known orbits the evidence is weaker.** Our own search of the velocities finds 47.3 days first and 9.57 days second, and shuffled data rarely does as well (0 and 1 of 1,000). The second model used a simpler search. It found the same two periods first, but gave its strongest peak a 10% chance of being a fluke. So the result rests on the orbits that TESS already knew.

**Newer transits.** TESS saw the star again in 2025 and 2026 (sectors 97 and 106), after the published work. Planets c and d still cross on time, within about 10 minutes. Updated clocks: c every 9.573098 ± 0.000008 days from BJD 2459640.2646 ± 0.0009, and d every 47.424977 ± 0.000063 days from BJD 2459895.3377 ± 0.0014. Single times are in `transits.csv`. For planet b one transit misses by 4σ, so we give no new clock for it.

## What could still be wrong

- All the velocities come from one instrument.
- The star may turn once in about 10.6 days, close to planet c's orbit. With different models of star spots, c stays between 5.7 and 7.2 Earths and d between 11.7 and 13.8.
- We assumed round orbits.
- We chose this star for display because it was the best case in the survey. Such cases can come out a little too heavy.

## Check it yourself

```
python3 hd22946/fit.py     # the tables above, a few seconds; needs numpy and pandas
```

Run it from the repository root. `velocities.csv` has the official velocities from [DACE](https://dace.unige.ch) with the ESO file names, `velocities_second_third.csv` the other two sets, and `output.txt` our output.

Based on observations collected at the European Southern Observatory under ESO programmes 0102.C-0456, 1104.C-0350, 108.2254 and 110.24CD. Planets found by NASA's TESS mission.
