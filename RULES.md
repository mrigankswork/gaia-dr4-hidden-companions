# Rules fixed before each test

**The scan** (written 31 December 2026, after TIC 165795955 had been found and before the scan was run)

- For each dip signal the period and dip time are held fixed. Eccentricity (0 to 0.85) and orientation are searched on a grid.
- Score = (chi-square of a constant velocity minus chi-square of the best orbit) / max(1, reduced chi-square of the orbit).
- The same fit is repeated at four wrong periods (0.91, 0.95, 1.05 and 1.09 times the true one) for every star. The threshold is the score that 1 wrong-period fit in 1,000 passes, and never below 25.
- A detection also needs K / error of at least 4, reduced chi-square below 3, and a score above all four wrong periods of the same star.
- "Interesting" means a companion of 5 to 120 Jupiter masses and 0.5 to 1.8 Jupiter radii. Every such hit gets a new TESS fit, a search with velocities alone, a neighbour check and a search for earlier claims.

**The ESO test** (written before any of the 20 spectra was downloaded)

- `data/eso_predictions.csv` holds the velocity that Gaia and TESS alone predict for every night. Its SHA-256 is `c70e0af1cf5d5acaa93ee32e49acd90b6302dc021786eac83c58a4c77420a7c3`, made on 31 December 2026 at 17:41 UTC. The time is our own record; no outside service stamped it. `code/predict_eso.py` remakes the file with the same hash.
- The 14 predictions for TIC 63940954 come from one orbit, so they are not 14 independent tests. The reordering test in `check_eso.py` (0 of 100,000) is the better measure.

**The injection test** (written 31 December 2026 at 18:21 UTC, after the scan and before the test was run)

- 6,000 made-up orbits are added to real Gaia velocities of stars where the scan found nothing. The star's own velocities are first shuffled over its visit times.
- Companion masses are log-uniform from 8 to 300 Jupiters, eccentricities uniform from 0 to 0.6. Period, dip time, visits and errors are the real ones.
- An orbit counts as found only if it passes the scan's own rules at the scan's own threshold (34.1). Results are reported by mass and by brightness, whatever they are.
- The same shuffled stars with nothing added measure the false alarm rate separately.

**Changes and mistakes**

- The scan was first run on part of the stars and repeated as more velocities arrived. The numbers here are from the final run. Of the TESS and community candidates outside the first list, only stars whose Gaia velocities scatter more than expected (p < 0.01) were scanned, so the tables cannot give rates.
- The nightly zero-point correction of FEROS was added after we had seen the first fit, because the leftover scatter (0.14 km/s) was larger than the measuring errors. Without it the mass of TIC 63940954 B is 0.0864 instead of 0.0847 Suns.
- The predictions used Gaia times in Gaia's own time scale (TCB). The scripts now convert them to TDB. The shift is 20 seconds and changes no number.
- An earlier version of our text said that TIC 63940954 B "is a star". A reviewer (another AI model) pointed out that the mass allows a brown dwarf at the 6% level, so we now say that it is not a planet and most likely a star.
- An earlier version of our own notes called all three objects new. A wider search on the day of posting found that two of them had been listed by others in the week before.

**The second batch** (1 January 2027): 18 more stars, with rules, code and predictions pushed before any spectrum was downloaded. See `batch2/RULES.md`.
