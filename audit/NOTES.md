# Choices made while writing audit.py, before any verdict was seen (1 January 2027)
- Exposures with |RV| > 90,000 m/s or error <= 0 are missing values. Exposures with error > 5 times the star's median error are dropped. Nights more than 8 robust sigma from the full fit are dropped once.
- Trial periods longer than 1.2 times the new data span are left out (the amplitude is not defined there).
- Frequency window sampled every 0.1/span, at most 41 points.
- "Current" periods of the other planets: archive default row; if it has none, the newest row with a period.
- Random seed 1.
- Star match: of the RVBank targets within 60 arcsec, the one with most exposures; for named binary components (HD 133131 A/B, HD 196067, HD 99492) the target of that name.
