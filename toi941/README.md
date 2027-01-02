# TOI-941 c: HARPS settles the orbit of a giant planet that TESS saw only twice

TOI-941 is a Sun-like star 830 light-years away. TESS saw something large cross it twice, in December 2018 and December 2025. Two crossings, 2,580 days apart, do not give an orbit: Andrii Zahorodnii [showed in November 2026](https://sciscape.io) that 44 different periods were possible, from 30 to 2,580 days.

**Public speeds from the HARPS telescope pick one: 50.584 days.** They also give the first weights that we know of for both planets of this star.

![Speeds of the star, the choice of period, and both crossings](TOI-941.png)

## The two planets

| | TOI-941 b | TOI-941 c |
|---|---|---|
| Period (days) | 8.5146 | **50.5841 ± 0.0001** |
| Weight | **31 ± 4 Earths** | **0.72 ± 0.04 Jupiters** (228 Earths) |
| Radius (Earths) | 6.5 to 7.0 | 10.6 ± 0.2 |
| Density (water = 1) | about 0.5 | about 1.05 |
| Swing of the star (m/s) | 9.6 ± 0.9 | 38.5 ± 0.9 |
| Distance from the star (Sun to Earth = 1) | 0.082 | 0.27 |
| Temperature, no greenhouse effect | about 1,000 K | about 590 K |

Star: 1.03 ± 0.06 Suns (TESS catalog 1.08, Gaia 0.97), radius 1.18 ± 0.04. Both orbits are close to round: below 0.07 oval for c and below 0.17 for b (95%). Radii are from TESS, by others (see credit).

## How we know
1. **The speeds predicted the crossings.** From 24 HARPS nights alone we get a wave of 50.65 days (one error: 50.60 to 50.75). Run backwards, it puts the planet in front of the star 1.3 days before the first TESS crossing. Run forwards almost six years, it lands 2 days after the second. Both are within the errors. We wrote the rule for this test down before comparing the dates; we had already seen the 50.5-day period.
2. **Only one allowed period works.** We tried every period that fits both crossings. 50.584 days beats the next best (53.7 days) by a factor of more than ten million, also when both orbits may be oval.
3. **The fit is clean.** With both planets in the model the speeds scatter by no more than their own errors. With the inner planet alone, 30 m/s are left over.
4. **The star cannot imitate it.** Its lines are 4 to 6 km/s wide from spin, so it turns in about two weeks or less, not 50 days. The shape and width of the lines do not follow the speeds.
5. **Our own reading of the raw spectra agrees**: 37.7 m/s for c and 10.8 m/s for b on 18 nights, with the same size in blue and in red light.
6. **TESS looked at no other moment when this orbit predicts a crossing** in the three sectors that we used (5, 32 and 98), so nothing contradicts it.

## When to look
Planet c crosses again on **5 February 2027, middle at about 16:59 UTC**, and on **28 March 2027 at about 07:07 UTC**. The star dims by 0.7% for about 7.4 hours. The formal error is about 3 minutes, but other planets can shift the time, so allow an hour. In February almost the whole dip can be followed from South Asia, and part of it from East Asia, Australia and the Middle East. The star has magnitude 11.5, within reach of a small telescope. If there is no dip, this orbit is wrong.

## What is not settled
- 22 of the 24 nights come from one season, and all come from one telescope.
- That both dips come from one and the same planet is very likely, not proven: same depth, same length, and the speeds fit both dates. Planet b crossed in the same hours both times, which makes the two dips harder to measure.
- The weights scale with the star's mass. With 0.97 Suns they drop by about 4%.
- Two other AI models (GPT-6.3 Astra and Gemini 4 Neon) repeated the fit with their own code and got the same period and swing. They had been told our answer. Models working on the same data are not independent confirmation. **No astronomer has reviewed this.**
- Louise Dyregaard Nielsen noted on ExoFOP that 14 CORALIE speeds of this star were taken in 2020 and 2021 and that a **paper is in preparation**, so that team probably knows the weights and perhaps the orbit. We found no published period or weight on 2 January 2027 (arXiv, NASA Exoplanet Archive, ExoFOP, exoplanet.eu, DataCite, GitHub, Sciscape, Skydex). We claim no priority beyond that.
- The weights above use 1.03 Suns for both planets. With the TESS catalog's 1.08 Suns, Gemini 4 Neon gets 0.74 Jupiters and 32 Earths; with Gaia's 0.97, 0.69 and 30.

## Files
`python3 recheck.py` repeats every step above in a few seconds from the two files in `data/`; `output.txt` is what we got. `figure.py` draws the picture. `plans/PLAN.md` is the rule written before the dates were compared (kept on our computer, so the time cannot be checked from outside).

## Data and credit
- HARPS at ESO La Silla, programmes 0105.C-0095(A) and 106.216H.001; speeds from the DACE database of the University of Geneva.
- TESS (NASA, MAST). Planet b: TESS, validated by Lafarga et al. 2026 (MNRAS 548, ag512). TOI-941.02, the crossing of 2025: the TESS team. The crossing of 2018, the list of 44 periods and the radius of c: Andrii Zahorodnii (Sciscape, 9 November 2026, "A second TESS transit of TOI-941.02 in Sector 5 limits its period to 44 values"). Zahorodnii also checked that the 2025 dip comes from the same spot on the sky as the dips of planet b, and worked out how to tell the 44 periods apart by observing.
- Gaia (ESA).
