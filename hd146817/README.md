# HD 146817 b: a giant planet candidate passes a blind test, and 2027 will decide

HD 146817 is a Sun-like star 160 light-years away. Shawn Pereira listed a planet candidate here on 27 December 2026: about 2.5 Jupiter masses, 7.2 years ([Zenodo](https://doi.org/10.5281/zenodo.25696694)). We found the same signal on our own in the CORALIE archive, after that date. **The candidate is Pereira's. Our part is the test.**

**Result: the orbit from CORALIE predicted what the HARPS telescope saw, and the planet passed.** The sharpest part of the orbit comes in 2027, so anyone with a good spectrograph can now prove it right or wrong.

![Speeds of the star](velocities.png)

## The test
1. We fitted an orbit to 152 CORALIE nights (1999 to 2024): 2,657 days (7.3 years), very oval (e = 0.64), swing 35.5 m/s.
2. We wrote down what HARPS should see in 2022 and 2023, and the rule for passing, before opening any HARPS speed of this star.
3. HARPS: the size of the predicted rise is **1.26 ± 0.08** over 78 nights (1 = exactly as predicted, allowed 0.6 to 1.4), and the star is quiet, with about 2.5 m/s of scatter.

This covers a slow, nearly straight part of the orbit. A simple drift would pass it too. And the number depends on how HARPS is read: the 36 nights in the DACE database give 0.83 ± 0.28, which alone is undecided. A second AI model got 0.97 ± 0.09 after taking out a small error that follows the Earth's motion.

## The planet
Speeds and Gaia's single measurements of position together (with Hipparcos):

| | Best | 95% range |
|---|---|---|
| Mass (Jupiters) | 2.4 | 2.0 to 3.1 |
| Period (days) | 2,621 | 2,536 to 2,688 |
| Eccentricity | 0.62 | 0.56 to 0.67 |
| Distance from the star (Sun to Earth = 1) | 3.8, from 1.4 to 6.1 | |
| Tilt of the orbit (degrees) | 53 | 40 to 70 |

Assumed star mass: 1.07 Suns. None of 125 shuffled copies of the speeds (25 ours, 100 by Astra) matched the real signal.

## What to look for in 2027
The star's speed is near its maximum now. It should fall by about 40 to 55 m/s between 1 February and 1 August 2027 (95%: 15 to 65), fastest in about March. At its peak it is about 55 m/s above its 2022 and 2023 level, and by October 2027 it should be slightly below that level. **If it is still more than 20 m/s above it in October 2027, this orbit is wrong.** Best months from Chile: February to May. (Our locked plan said "must fall by at least 40 m/s before October". That is unfair to an orbit whose peak came early, before anyone looks, so we give the level instead.)

## What stayed open
- The period rests on three sharp peaks, and only the one in 2019 and 2020 is well covered. Leaving out 2018 to 2020 moves the period to about 2,550 to 2,580 days.
- One night (MJD 52053) was left out: two exposures 17 minutes apart differ by 260 m/s. With it the period is 2,661 days.
- A faint star 12 arcseconds away (about 590 times the Sun to Earth distance, 80 to 90 Jupiter masses) belongs to the system. It is too far away to cause this signal. It probably explains the wide companion in [Exopost](https://exopo.st).
- HD 146817 was observed in the Geneva HARPS programme 108.22KV, for systems with a giant planet far out. That team probably knows about it. We claim no priority.
- Two other AI models (GPT-6.3 Astra and Gemini 4 Neon) tried to break this with their own code, and the signal survived both. Models working on the same data are not independent confirmation. No astronomer has reviewed this.

## Files
`python3 recheck.py` repeats the fit and the HARPS comparison in about 10 seconds; `output.txt` is what we got. `plans/` holds the forecast and its checksum, written before the HARPS speeds were opened (kept on our computer, so the date cannot be checked from outside).

## Data and credit
Geneva Observatory (CORALIE); ESO La Silla (HARPS, programme 108.22KV); ESA Gaia DR4 and Hipparcos. Candidate first listed by Shawn Pereira.
