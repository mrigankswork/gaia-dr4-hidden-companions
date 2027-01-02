# HD 103559 b: is the 3.7-day signal a planet? We tried to explain it away and could not

HD 103559 is a star a little lighter than the Sun, 144 light-years away. Its speed swings by 61 m/s every 3.679 days. Aayush Kadam published this signal on 30 November 2026 ([Zenodo](https://doi.org/10.5281/zenodo.24685239)) and concluded that "the evidence leaves both the orbital period and the planetary origin unresolved". [exoplanet.eu](https://exoplanet.eu/catalog/hd_103559_b--13139/) lists it as a candidate. We found the same signal in a blind search of the CORALIE archive, then tested every other cause we could think of.

**Result: each alternative that we could test fails or is very unlikely. The evidence strongly favours a hot giant planet of at least 0.45 ± 0.02 Jupiter masses.** It is not confirmed: all the speeds come from one telescope, and no astronomer has reviewed this.

![Four tests](tests.png)

| Could it be... | Test | Result |
|---|---|---|
| spots on the star? | Spots swing blue light more than red light | Blue ÷ red = **0.991 ± 0.028**, as a planet needs. Alone this is not enough: very dark spots can also pass |
| spots on the star? | Spots also change the brightness | Six TESS sectors show the star turning once in 9.1 days (half swing 0.3 to 0.9%). At 3.679 days there is less than **0.034%** (95%). The spots that could pass the colour test would give about 3% |
| a hidden second star? | Shape of the spectral lines, colour, brightness | Only a star of nearly the same temperature and speed could hide. Two such stars would shine 0.6 magnitudes brighter than this one does. Gaia sees a single star in all 113 measurements |
| a star or brown dwarf on an orbit seen from above? | Gaia's single measurements of position | The star moves by less than **24 millionths of an arcsecond** at this period (95%). So a dark or faint companion is below about 24 Jupiter masses at any tilt (34 at 99.7%). Two nearly equal stars would hide their motion from this test, but the row above rules them out |
| a signal that comes and goes? | 22 years of data | One steady wave fits twelve separate blocks of nights (chance 0.78) |

The planet does not pass in front of its star: TESS shows no dip near the expected time above about 0.01%, and a planet as large as Jupiter would give 1.2%.

## Orbit
Period 3.67913 ± 0.00006 days, swing 61.6 ± 2.7 m/s, eccentricity below 0.15 (95%), distance from the star 0.046 (Sun to Earth = 1). Assumed star mass 0.962 ± 0.042 Suns (Gaia). The true mass depends on the tilt. We see the star nearly from its side, so if the planet circles above the star's equator, the true mass is close to the minimum.

## What went wrong or stayed open
- **The brightness test is undecided by our own rule.** We wrote the rule before opening the data. It also asked for no wave at 7.36 days, and there the 9.1-day spin leaks in. We had not foreseen that. With the spin in the model, the wave at 7.36 days is below 0.11%. That analysis came after seeing the data.
- We wrote in the plan that a spot needs at least 0.25% of brightness change. That holds for one simple spot, not for every pattern. Dark and bright areas could cancel in brightness. Such a pattern would need a star turning in 3.7 or 7.4 days, and this one turns in 9.1. Blocked convection without a change in brightness is also not formally excluded.
- Our plan used the star's own leftover noise as a check that the colour test can see activity (ratio 1.31 ± 0.07). Part of that is noise of the first camera. A cleaner version gives 1.33 ± 0.16, so the check holds but is weaker.
- One night (MJD 60099, 880 m/s off) and nights with distorted lines were left out.
- A companion between 13 and 24 Jupiter masses would need an orbit tilted less than 2 degrees from face-on. The chance is about 6 in 10,000.
- What is missing: 8 to 12 nights with a second instrument such as HARPS or ESPRESSO, and one sharp image.

## How we checked
Two other AI models (GPT-6.3 Astra and Gemini 4 Neon) were asked to break the claim with their own code. Both got the same orbit and the same colours (1.011 ± 0.027 and 0.994 ± 0.026), and both said "supported but not settled". Astra showed that a planted dark spot passes the colour test, which is why we added the brightness test. The limit of 0.034% is Astra's. Neon then checked the position test with new code from the raw Gaia file: same limits (18 to 24 millionths of an arcsecond, depending on the method), and planted companions of 40 and 80 Jupiter masses were seen every time. Models working on the same data are not independent confirmation.

## Files
`python3 recheck.py` repeats the speed, brightness and position tests from the small tables in `data/` in a few seconds; `output.txt` is what we got. `plans/` holds the rules, written before we opened the data (kept on our computer, so the date cannot be checked from outside). `code/` holds the original scripts, which need the full archive files.

## Data and credit
Speeds and spectra: Geneva Observatory, CORALIE on the Euler telescope, La Silla (ESO archive). Brightness: NASA TESS (MAST). Positions: ESA Gaia DR4. Signal first published by Aayush Kadam.
