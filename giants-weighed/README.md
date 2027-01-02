# Four giant planets weighed, and we found no earlier weight for any of them

TESS listed these four as planet candidates: something dims each star on a schedule. That gives a size, not a weight, and a small star can pass for a giant planet. The HARPS telescope in Chile looked at all four between January 2023 and 2025, and its spectra are public. We measured the speeds of the stars from those spectra. **Each star moves back and forth exactly in step with the dips, by the amount that a planet causes.**

![Speeds of four stars along the orbit, and the four planets among those already weighed](giants.png)

| | TOI-6409 b | TOI-6596 b | TOI-6440 b | TOI-4262 b |
|---|---|---|---|---|
| **Weight (Jupiters)** | **1.34** (1.23 to 1.45) | **0.37** (0.32 to 0.44) | **1.0** (0.8 to 1.2) | **0.78** (0.65 to 0.91) |
| Weight (Earths) | 426 | 119 | 316 | 247 |
| Swing of the star (m/s) | 206 ± 7 | 24.6 ± 3.6 | 111 ± 20 | 75 ± 11 |
| Period (days) | 1.530 | 26.162 | 3.819 | 5.998 |
| Radius (Earths, by the TESS team) | 19.2 ± 0.9 | 10.1 ± 0.5 | 10.8 ± 0.8, uncertain | 11.4 ± 0.5 |
| Density (water = 1) | 0.33 | 0.63 | uncertain | 0.9 |
| Temperature, no greenhouse effect | 2,450 K | 750 K | 1,710 K | 1,370 K |
| HARPS nights | 14 | 21 | 12 | 6 |
| How sure | strong | strong | strong | good, but few nights |

- **TOI-6409 b** is a swollen giant, 1.7 times as wide as Jupiter, so close to its star that a year lasts 37 hours. Of 1,559 crossing planets with a measured weight in NASA's list, 29 are wider.
- **TOI-6596 b** is the calm one: about as wide as Jupiter but almost three times lighter, on a 26-day orbit around a fairly bright star (magnitude 11.0) 720 light-years away. NASA's list has about a hundred weighed giants with orbits above 20 days, and 37 of them have a star brighter than magnitude 11.3. Bright stars make the air of a planet easier to study.

## How we know
1. **The timing was fixed first.** The dips say when the star must move towards us and when away. The speeds fit that timing within 4% of an orbit for all four, although nothing forced them to.
2. **Chance does not do this.** We shuffled the nights 300 times per star. No shuffle matched the real data for three of the stars, and 3 of 300 did for TOI-4262.
3. **No single night carries it.** Leaving out any one night changes no swing by more than 15%.
4. **Blue and red light agree** within the errors for all four. A hidden second star would usually make them differ.
5. **No star can hide in the weight.** All four are far below the 13 Jupiters where brown dwarfs begin.
6. **Two other AI models tried to break it.** GPT-6.3 Astra got TOI-6596 and TOI-6440 without our numbers and found 24.0 ± 3.0 and 115 ± 18 m/s. It rated TOI-6409, TOI-6596 and TOI-6440 "strong" and TOI-4262 "supported". Gemini 4 Neon remeasured the spectra of TOI-6409 and TOI-4262 in its own way, found 204 ± 9 and 78 ± 10 m/s, and gave the same grades. For those two both models had our answer. Models that work on the same data are not independent confirmation.

## Limits
- **No astronomer has reviewed this**, and all speeds come from one telescope.
- **TOI-4262** has six nights. Without the dips a period of 1.2 days would fit as well. Neon prefers an error of ± 13 m/s.
- **TOI-6440** keeps a scatter of 36 m/s that its planet does not explain: the star, or something else. The swing was larger in the first seven nights (131 ± 22) than in the last five (75 ± 38). The dip is short, so the planet probably only grazes the edge of the star and the radius is uncertain: the depth alone would give about 8 Earths.
- **TOI-6596**: the depth of its lines follows the speeds (correlation 0.50). Both follow the quality of the night, and the swing stays (21.5 ± 4.3) when only the 14 best nights are used.
- The weights scale with the masses of the stars, which we took between the Gaia and TESS catalogs: 1.24 ± 0.14, 1.08 ± 0.11, 1.28 ± 0.15 and 1.25 ± 0.17 Suns in the order of the table. Orbits are taken as round.
- We found no weight for these planets on 2 January 2027 (arXiv, NASA Exoplanet Archive, ExoFOP, DataCite, GitHub, Sciscape, Skydex). The teams that took the data probably have their own.

## Checked against somebody else: two weights that Erik Roske published first
We measured two more planets and then found them in [Erik Roske's list](https://github.com/ERoske/planet-brown-dwarf-candidates) of 26 December 2026. **The credit for these weights is his.** Our numbers agree:

| | Roske | This work |
|---|---|---|
| TOI-829 b | 19 (16 to 22) Earths | 19 (15 to 23) Earths |
| TOI-2339 b | 129 (108 to 150) Earths, oval 0.36 | 119 (99 to 140) Earths, oval 0.36 |

Louise Nielsen's team has a paper on TOI-829 in preparation, according to ExoFOP.

## Not settled: TOI-3430 and TOI-2401
- **TOI-3430** (5.09 days) moves in step with its dips by 53 ± 9 m/s, but we claim no planet. The swing is larger in red light (67 ± 7) than in blue (42 ± 11). WASP's follow-up in 2016 saw a dip of about 0.8%, TESS sees 0.4%. Roske could not settle it either. A second star in the light could do this.
- **TOI-2401** (5.87 days) shows 50 to 80 m/s, but the speeds follow the depth and shape of the star's lines. That points to the star itself.

## Files
`python3 recheck.py` repeats the table, the shuffles and the blue and red test in a few seconds; `output.txt` is what we got. `figure.py` draws the picture. `data/` has every speed that we measured, in full light, blue and red, and `planets.csv` with the timing. Speeds: each public spectrum is compared with the average of all spectra of the same star. The output also lists the next crossings.

## Data and credit
- **HARPS** at ESO La Silla, programmes 114.27NN (TOI-6409), 112.261U (TOI-6596), 112.25YE (TOI-6440), 110.2460 (TOI-4262), 0105.C-0095 and 106.216H (TOI-829), 108.22A8, 106.21ER, 109.239V and 110.23YQ (TOI-2339), 0100.C-0847 and 0102.C-0414 (TOI-3430). Spectra from the ESO Science Archive; TOI-829 and TOI-2339 from DACE, University of Geneva.
- **Planet candidates, periods and radii:** the TESS mission (NASA) and the TESS Follow-up Observing Program (ExoFOP), whose observers also followed the dips of all four from the ground. TOI-2339 was also found by Marco Montalto. TOI-3430 was first a WASP candidate.
- **TOI-6440:** David Latham's note on ExoFOP (February 2024) already had a swing of about 103 m/s from 17 TRES spectra, with a scatter of 96 m/s. Our value agrees.
- **Comparison planets:** NASA Exoplanet Archive, 2 January 2027. **Star data:** TESS Input Catalog, Gaia (ESA).
