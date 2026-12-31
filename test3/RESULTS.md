# Test 3: results for TOI-6700, TOI-3084 and TIC 250367029

Rules and predictions were pushed at 20:24:59 UTC on 31 December 2026 (commit `8d96055`). The first spectrum was downloaded at 20:25:04 UTC. No professional astronomer has checked any of this.

## Scores by the posted rules

| star | question 1: Gaia's prediction | question 2: ESO spectra at the TESS period |
|---|---|---|
| TOI-6700 | refuted | not detected (8 of 28 spectra usable) |
| TOI-3084 | refuted | hint, K = 159 ± 34 m/s. **It vanishes once a bug in our code is fixed** (see below) |
| TIC 250367029 | refuted | not detected at the listed period |

All three Gaia predictions failed, as we had said to expect. Gaia's hint at these periods was noise.

## The surprise: TIC 250367029 is not a warm Jupiter, and its listed period is wrong

Everything in this section was done **after** the spectra were opened, so it is exploration and not a pre-registered result.

![Orbit and dips of TIC 250367029](../figures/tic250367029.png)

TIC 250367029 (TYC 8288-1207-1) is on the public TESS candidate list as a warm Jupiter with a 22.3095 day period. The HARPS velocities swing by 12 km/s, far too much for a planet, and no orbit at 22.3095 days fits them (the best one misses by 2 km/s).

| | value |
|---|---|
| Period | **27.26823 ± 0.00008 days** (listed: 22.3095) |
| Eccentricity | 0.558 ± 0.001 |
| Swing of the star, K | 6.091 ± 0.008 km/s |
| Companion mass | **0.085 ± 0.005 Suns (88 ± 5 Jupiters)** for a star of 1.20 ± 0.10 Suns |
| Companion radius | 1.1 ± 0.1 Jupiters |
| Mid-dip time | BJD 2460091.005 ± 0.003 |

**What it is.** Most likely a very small star near the lowest mass a star can have (about 0.075 to 0.080 Suns). There is a 17% chance that it is below 0.080 Suns, where a brown dwarf becomes possible. The uncertainty comes almost entirely from the mass of the main star: with the TESS catalogue's lower value (1.09 ± 0.15 Suns) the companion would be 0.079 ± 0.007 Suns.

**Why we believe the orbit:**
1. All 16 HARPS velocities fit one orbit, with about 23 m/s left over for the 15 good spectra. A second method (`survey/template.py`, each spectrum against the star's own average) gives the same velocities to 13 m/s.
2. Gaia's 24 velocities (2015 to 2020) played no part in finding it. They fit the same orbit once the period moves within its HARPS error (27.26 to 27.28 days): chi-square 27, against 145 for a steady star, and the offset between the two telescopes comes out as zero within its error.
3. The orbit from the velocities alone says when the dips must fall. We computed those times before looking at the TESS data:

| TESS sector | predicted mid-dip (BJD − 2457000) | deepest dip found by a blind search |
|---|---|---|
| 11 (May 2019) | 1618.70 ± 0.20 | 1618.53 |
| 38 (May 2021) | 2354.89 ± 0.13 | 2354.76 |
| 65 (May 2023) | 3091.08 ± 0.06 | 3091.01 |
| 102 (March 2026) | 4127.20 ± 0.04 | no usable data at that time |
| 103 (April 2026) | 4154.47 ± 0.04 | 4154.49 |

**Why the listed period is wrong.** 33 × 22.3095 and 27 × 27.2682 are both 736.2 days, the gap between the dips of 2021 and 2023. With one dip in each of the older sectors, both periods fit. The 2026 dip and the velocities rule out 22.3095 days. The four dips alone would also allow 40.9 or 81.8 days; the velocities rule those out.

**A forecast anyone can check.** The next dips should be centred on 21 January 2027 at 15:32 UTC, 17 February at 21:58 UTC and 17 March at 04:24 UTC, each give or take 0.1 hours. Each lasts about 10 hours and is 0.35% deep.

**Limits.** The star's mass is a catalogue estimate, not our measurement. We used the TARS light curves for 2019 to 2023 and raw QLP flux for 2026, because the standard QLP light curves smooth these long dips away. A star nearby varies every 0.45 days and leaks into some light curves. We found no published orbit or mass for this star, but the search was done by an AI and could have missed one.

**Credit.** The candidate was listed by S. Grunblatt in March 2024. The HARPS spectra come from programme 114.277Z (Wittenmyer, Grunblatt: "Extending the boundaries of the population of planets orbiting giant stars"). That team has had these data since 2025 and may well know this already.

**Blind check.** A second AI model (GPT) got the same public files, without our orbit, and wrote its own code. It found 27.2682 ± 0.0002 days, K = 6.088 ± 0.019 km/s, eccentricity 0.559 ± 0.001 and the same four dips (1618.51, 2354.76, 3091.01, 4154.46). It saw no second star in the spectra, no link with the line shapes and no second eclipse, and it notes that a very close, unresolved neighbour cannot be excluded. Two AI models agreeing is not the same as a check by an astronomer.

## TOI-3084: a hint that was our own bug

By the posted code this star showed a hint of a planet of about 1.2 Jupiters. One of the 47 FEROS spectra had corrupted values near the oxygen lines, and that spoiled the zero-point correction of all the others. With the bad values clipped (`survey/combine.py`, changed after this test) the hint is gone: K = 70 ± 43 m/s, and 4% of wrong periods do as well. **Result: no detection. The companion weighs less than 1.2 Jupiters (95%)**, if the orbit is close to the listed one. So it is no brown dwarf, and a planet remains possible. Spectra: HATSouth and MPIA programmes 094.A-9005, 095.A-9004, 096.A-9004, 097.A-9006, 0101.A-9008, 0101.A-9029 and 097.C-0571.

## TOI-6700: spinning too fast

The star spins at about 31 km/s, which smears its lines. With a wide-line fit made for such stars, 24 spectra are usable, but the errors stay near 1 to 4 km/s. **Result: no detection, companion below about 48 Jupiters (95%).** Spectra: WINE programmes 112.265K, 113.26XQ and 114.27TE (Hobson; Trifonov).

## Files

`velocities.csv` (every spectrum, as measured by the posted code), `gaia_verdicts.csv`, `fit.csv`, `broad_167085203.csv` (wide-line fit), `tic250367029/` (dips, figure, fits, and the blind velocities). To rerun the fits, put the TARS, SPOC and QLP light curves of this star from MAST in `tic250367029/lc/`, then run `python3 test3/tic250367029/joint.py test3/tic250367029` from the repository root, `transit.py 1 500` (also 2, 3, 4) inside the folder, and `final.py test3/tic250367029` from the root.
