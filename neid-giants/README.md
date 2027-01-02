# Eight giant planets weighed with public NEID speeds

TESS lists thousands of stars that something crosses on a schedule. That gives the size of the object, not its weight, and a small star can pass for a giant planet. The NEID spectrograph in Arizona has watched many of these stars, and its speeds are public. We went through **all** of them. Eight more candidates turn out to have the weight of a giant planet, and we found no earlier weight for any of them.

![Speeds of eight stars along the orbit, and the test on planets that others had weighed](neid-giants.png)

| | Weight (Jupiters) | Swing of the star (m/s) | Orbit (days) | Radius (Jupiters, TESS) | Density (water = 1) | Nights | How sure |
|---|---|---|---|---|---|---|---|
| **TOI-5241 b** | **5.9** (5.4 to 6.4) | 743 ± 8 | 4.840, oval 0.20 | 1.08 | 5.9 | 8 | strong |
| **TOI-3830 b** | **0.59** (0.54 to 0.64) | 84 ± 5 | 3.249 | 0.92 | 0.9 | 9 | strong |
| **TOI-3812 b** | **0.27** (0.24 to 0.30) | 37 ± 3 | 3.885 | 1.09 | 0.27 | 10 | strong |
| **TOI-6175 b** | **0.38** (0.31 to 0.44) | 48 ± 7 | 4.188 | 1.22 | 0.26 | 10 | strong |
| **TOI-3875 b** | **0.42** (0.34 to 0.50) | 48 ± 8 | 6.084 | 1.07 | 0.43 | 8 | strong |
| **TOI-5195 b** | **0.69** (0.59 to 0.78) | 87 ± 4 | 3.152 | 1.13 | 0.6 | 8 | good |
| **TOI-5461 b** | **1.66** (1.5 to 1.9) | 161 ± 12 | 7.460 | 1.06 | 1.8 | 5 | good |
| **TOI-3737 b** | **1.1** (0.95 to 1.3) | 125 ± 12 | 5.561, perhaps oval | 1.36 | 0.5 | 15 | good |

- **TOI-5241 b** is the heavyweight: almost as heavy as six Jupiters, hardly larger than one, on an oval orbit. Oval orbits this close to a star are rare, because tides make them round.
- **TOI-3812 b and TOI-6175 b** are the opposite: as wide as Jupiter or wider, but about a third of its weight. Both would float on water with three quarters of their body above the surface.

## The test that comes first
Before trusting a new weight we weighed planets whose weight was already published, with the same code. NEID has watched 71 of them often enough. For the 21 with a clear swing, our result is right on average (ratio 1.00) and **19 of 21 agree** within two errors. The two misses are TOI-530, a faint red star for which the archive's speeds are useless, and TOI-6016 (193 m/s, published 125). Over all 71 the ratio is 0.96 and 80% agree. We had asked for 5% and 80% beforehand.

## How we know
1. **The timing was fixed first.** The crossings say when the star must come towards us and when it must move away. We used TESS's dates as they are. When we let them go free, they move by less than 6% of an orbit.
2. **Chance does not do this.** We shuffled the nights 300 times per star; at most 3 shuffles did as well.
3. **No single night carries it.** Leaving out any one night changes no swing by more than 17%.
4. **Blue and red light were measured separately** from the spectra. They agree within two errors, except in TOI-3812 (27 ± 6 blue, 44 ± 4 red, 2.4 errors apart) and nearly so in TOI-5195 (71 ± 13, 97 ± 6). In most of the stars blue comes out a little lower, which smells of a small fault in the blue half of the archive's speeds rather than of a second star.
5. **A second telescope agrees where it can.** David Latham's public notes on ExoFOP give a few speeds from the TRES spectrograph. For TOI-5241 they give a swing of 757 ± 45 m/s (ours: 743), for TOI-5461 181 ± 28 (161), for TOI-3737 87 ± 29 (125), for TOI-5195 40 ± 36 (87).
6. **None can be a star.** All are far below 13 Jupiters.

## Why some are only "good"
- **TOI-5195**: Gaia sees its position wobble a little more than it should (RUWE 1.6), which may mean a second, unseen companion.
- **TOI-5461**: only five nights, although a second telescope agrees.
- **TOI-3737**: the star spins fast, so its lines are wide and the shape test is blunt. The oval shape is not secure: a round orbit gives 110 m/s.
- **TOI-3875** keeps its grade by our rule, but a faint star stands 2 arcseconds away and the crossing is V-shaped, so its radius is uncertain.

## Not settled
**TOI-5209 b** (186 ± 29 m/s, 1.3 Jupiters) keeps 60 m/s of unexplained scatter and its lines change shape. **TOI-4077 b** (30 ± 4 m/s, 0.2 Jupiters) swings 47 ± 12 in blue and 17 ± 5 m/s in red light. Their speeds are in `data/`, but we claim neither. TOI-4766 and TOI-5227 have too few nights.

## Limits
- **No astronomer has reviewed this.** All speeds come from one telescope and its standard software.
- The teams that asked for these spectra probably have their own weights and may be writing papers. They are the teams of **Thomas Beatty** (TOI-5241, TOI-5195), **Gáspár Bakos** (TOI-3830, TOI-3812, TOI-6175), **Samuel Yee and Joshua Winn** (TOI-3875, TOI-3737, TOI-5461).
- We found no earlier weight on 2 January 2027 (arXiv, NASA Exoplanet Archive, ExoFOP, exoplanet.eu, orbitlight, Erik Roske's list, GitHub, Sciscape, Skydex). David Latham's notes contain rough guesses from two or three TRES spectra: less than half a Jupiter for TOI-5195, about five for TOI-5241, about two for TOI-5461.
- The weights scale with the star masses from the TESS catalog, which have errors of 10 to 20%. Orbits count as round unless an oval one is clearly better.

## Files
`python recheck.py` repeats the table and the tests in a second; `output.txt` is what we got. `data/` has every speed (full light, blue, red, line shape), `planets.csv`, `controls.csv` with the 71 known planets, and `tres_check.csv`. `plans/` has the rules we wrote before grading.

## Data and credit
NEID at the WIYN telescope, Kitt Peak, from the NEID Archive at NExScI; the programs are in `data/planets.csv`. Planet candidates, periods and radii: the TESS mission (NASA) and ExoFOP. TRES speeds: David Latham and the TRES team. orbitlight (by phanerozoic) validated TOI-3830 b and TOI-5241 b statistically, and RAVEN (Lafarga and others, 2026) vetted several of them.
