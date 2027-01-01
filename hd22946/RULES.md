# First weights from public ESPRESSO/HARPS velocities on DACE (rules written before any velocity was fitted, 1 January 2027, 17:25 IST)
Seen before: number of nights per star, predicted sizes, and that TOI-4336 A b is already weighed (Parc 2026, 3.33 +- 0.36 Earths, so it is a control), TOI-700 (Gilbert) and TOI-262 b are taken.
Sample: TESS planets or candidates not false positives, no published mass in NASA's table, at least 13 nights of public ESPRESSO or HARPS on DACE.
Period and transit time fixed from TESS. Circular. One free signed size K per planet; offset per instrument and per ESPRESSO block (fibre change June 2019; ramp-up after December 2020); one trend. Nightly means. Exposures with drs_qc false or error > 3 x median dropped.
White model: extra scatter fitted, floor 0.3 m/s. GP model: plus quasi-periodic star noise, hyperparameters marginalised.
Control: the same fit at 2,000 random phases and nearby periods.
WEIGHED: K/error >= 5 in the white model, >= 4 in the GP model, and at most 2 of 2,000 controls as large; free-phase fit agrees with the transit phase within 2 sigma; activity index not significant at the period.
HINT: K/error 3 to 5. LIMIT: otherwise, 97.5 % upper limit.
Before any claim: search for earlier masses of each planet (arXiv, ADS, ExoFOP, NASA, Skydex, GitHub, Zenodo). All targets reported.
