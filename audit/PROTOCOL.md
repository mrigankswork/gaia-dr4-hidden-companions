# Do published planets survive data their discoverers had not seen?   (protocol, 1 January 2027)

Written before any velocity was fitted for this test. Only counts of nights per star were looked at.

## Sample
- Planets: NASA Exoplanet Archive `ps` table (ps.csv here), discovery method "Radial Velocity", controversial ones included.
- Velocities: HARPS RVBank v2 (`../rvbank/HARPS_RVBank_ver02.csv`), column RV_mlc_nzp (fallback RV_drs_nzp if fewer than half the exposures have it). Nightly weighted means.
- "New" data: nights on or after the 1st of the month AFTER the month of `disc_pubdate`. Nothing earlier is used in the verdict.
- Match by position (60 arcsec). If several RVBank targets fall inside, take the one that is the named star; note every such case. Never mix the components of a binary.
- Testable only if: at least 12 new nights; the new data span at least 1.0 published period; nights >= free parameters + 6.

## Fit (new data only)
Linear least squares, weights 1/(error^2 + jitter^2), jitter set so that reduced chi-square is 1 with the full model.
Columns: one zero point for each block (before JD 2457163, 2457163 to 2458930, after 2458930; a block with fewer than 4 nights is dropped), a linear trend, the other published planets of the star (sine and cosine at their current default periods, plus the first harmonic if e > 0.2), and the tested planet (sine and cosine, plus the first harmonic if e > 0.2).
Another planet with a period longer than the new data is replaced by a quadratic term.
Statistic A = amplitude of the tested planet's fundamental, maximised over frequency within f_pub +- max(3 sigma_f, 0.5/span).

## Reference distributions (real noise, not simulated)
Take the residuals with the tested planet removed but everything else added back. Draw 2000 trial periods log-uniformly within a factor 2 of the published one, leaving out those within one resolution element (1/span) of the tested planet or of another published planet.
- H0 (no planet): A measured at each trial period in the same way.
- H1 (planet as published): the published orbit (K drawn from its published error, 10% if none; published e and omega, random phase) injected at each trial period, then measured in the same way.
- p0 = share of H0 values >= A. p1 = share of H1 values <= A.

## Verdicts
- PERSISTS: p0 <= 0.001 and p1 > 0.001.
- FADED: p1 <= 0.001 and p0 > 0.01.
- CHANGED: p0 <= 0.001 and p1 <= 0.001 (something is there, but weaker than published).
- UNDECIDED: everything else. Also UNDECIDED if the formal error of A at the published period is more than 1.5 times its median over the trial periods (bad sampling at that period).
Each planet is tested twice: with the first published solution that has a period and K, and with the archive's current default solution. FADED needs FADED with both. PERSISTS needs PERSISTS with either. About 200 planets at 0.001 should give about 0.2 false FADED by chance.

## Controls, run before the verdicts are read
- Positive: planets with K > 50 m/s and period < 100 days must all PERSIST (any failure means a bug or a wrong match, and is looked into and reported).
- Negative: 200 fake planets, same K and e as real ones in the sample, at random periods in the same stars: PERSISTS in at most 1%.
- Injected: 200 fake planets added to the real data: FADED in at most 1%.

## For every FADED or CHANGED planet, afterwards
1. Same test with the pipeline velocities (RV_drs_nzp). 2. Same fit on the data before publication: was the signal in HARPS then? 3. ESPRESSO public velocities if there are any. 4. Period against rotation, its harmonics, yearly and daily aliases, and the activity columns (Halpha, CRX, dLW, FWHM, BIS, RHKp) in old and new data. 5. Leave-one-season-out. 6. Full-text search: has someone already withdrawn or disputed it? 7. Is it still listed as confirmed?
Only a planet that fails 1 as well, and for which no other explanation is found, is reported as "not seen in new data". We say "not seen", not "does not exist".

## Headline numbers
How many tested, PERSISTS, FADED, CHANGED, UNDECIDED; the same split by K above and below 5 m/s, by year, and for planets in the temperate zone. All are reported, whatever they show.
