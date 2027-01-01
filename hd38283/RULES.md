# HD 38283 b: does the published planet predict the HARPS velocities?   (1 January 2027)
Not a blind test: the HARPS nights and their small scatter (3.2 m/s) were seen before this was written. It was picked because it nearly failed the audit (../audit). The prediction itself uses only the AAT velocities.
1. Fit the AAT velocities (Tinney et al. 2011, Table 2) alone with the three published models: one eccentric planet, one circular planet, two circular planets. Must reproduce their Table 3 within errors, or stop.
2. Sample each model's posterior from AAT alone (MCMC, jitter free). Each sample predicts the HARPS curve. Predictive likelihood = mean over samples of the HARPS likelihood with zero point and jitter integrated out. Compare with "no planet".
3. Claim "not seen by HARPS" only if every published model is disfavoured by a factor above 150 (ln 5) in BOTH HARPS reductions (SERVAL and ESO pipeline), and stays above 20 (ln 3) when any one observing month is left out.
4. Power: HARPS data made by adding the published planet to the real HARPS residuals must favour the planet by more than 150 in at least 95% of draws. Otherwise "not tested".
5. Also report: joint AAT + HARPS fit, what is left of the one-year signal, and whether AAT alone prefers exactly one year.
