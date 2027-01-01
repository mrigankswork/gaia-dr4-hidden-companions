# Blind task A: HD 22946 (TOI-411, TIC 100990000)
Three transiting planets are known. Published (Garai et al. 2023, arXiv 2306.04468): star 1.098 +- 0.040 Suns, 1.117 +- 0.009 solar radii.
| planet | period (d) | transit time (BJD) | radius (Earths) | published weight |
|---|---|---|---|---|
| b | 4.040295 | 2458385.7321 | 1.362 +- 0.040 | below 13.71 (3 sigma) |
| c | 9.573083 | 2459161.60861 | 2.328 +- 0.039 | below 9.72 |
| d | 47.42489 | 2459136.5372 | 2.607 +- 0.060 | below 26.57 |
Data: `velocities.csv` (DACE, ESPRESSO, rjd = BJD - 2400000), and the raw spectra. ESPRESSO had a hardware change in June 2019.
Question: what does each planet weigh, and how sure is it? Write your rules first (limit for "measured", noise models, tests), with a sha256, then fit. Include a search that does not know the orbits, halves, star-noise models, and planted signals.
