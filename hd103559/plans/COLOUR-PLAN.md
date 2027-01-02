# HD 103559: is the 3.679-day signal a planet or the star itself? Plan, written before the colour data were opened
The signal was published by Aayush Kadam (Zenodo, 30 November 2026, doi 10.5281/zenodo.24685239), who left its origin open. We found it again in a blind search. Seen before writing: speeds, widths and bisectors of all nights from the file headers, and one file's layout (no order speeds).
**Idea.** A planet moves all colours by the same amount. Spots move blue light more than red light, because spots stand out more in the blue.
**Data.** The 234 CORALIE files (69 orders, about 390 to 680 nm). Each order's line profile is divided by its own continuum and given one fixed weight for all nights (median contrast x root of median flux), so a change of sky colour cannot shift the speed. Orders are split into a blue and a red half with equal total weight squared. Speed of each half = centre of a Gaussian fitted to the summed profile.
**Fit.** Circle at P = 3.67913 d, phase fixed from all nights together, free zero point per instrument period, scatter added per half and instrument period. The night MJD 60099.68 (speed 880 m/s off) and nights with a distorted line (6 robust errors) are left out. Errors from 500 resamplings of nights.
**Rule.** R = K(blue)/K(red).
- PLANET-LIKE: R within 2 errors of 1, error of R below 0.10, and R below 1.15 at 97.5 %.
- STAR-LIKE: R above 1.10 by 2 errors.
- Otherwise UNDECIDED.
**Timekeeping test** (the nights were already seen, so this is a description, not a blind test): swing and phase in 12 blocks of nights must agree with one constant wave (chi-squared probability above 1 %).
**Control.** The leftover speeds after the wave is removed should come from the star (they follow the bisector, r = -0.55). If the method can see colour at all, blue leftovers should differ from red ones more than the 3.679-day wave does. Second control: HD 23079 b, a known planet (736 d), must give R = 1 within 2 errors.
