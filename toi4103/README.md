# TOI-4103: a hidden companion of 13 Jupiters, shown three ways

TOI-4103 is a Sun-like star 800 light-years away in Draco. TESS saw a giant planet cross it every 12.27 days. **We find that a second, much heavier object circles farther out, and three kinds of data show it separately:**

1. **The star wobbles on the sky.** Gaia's fourth data release (December 2026) lists this star with an orbit of about 1,320 days, as an unconfirmed candidate.
2. **The star speeds up and slows down.** Public spectra from the NEID spectrograph show the same orbit.
3. **The inner planet crosses early and late.** The pull of the outer object shifts the crossings seen by TESS by one to two minutes, as that orbit predicts.

![Speeds of the star for both bodies, the shifted crossings, and the weight from each kind of data](TOI-4103.png)

## The system

| | Inner planet, TOI-4103 b | Outer companion |
|---|---|---|
| Weight (Jupiters) | **2.44 ± 0.13** | **12.8** (12.0 to 13.7; 95%: 11.2 to 14.7) |
| Orbit (days) | 12.27407 | 1,295 ± 10 (3.5 years) |
| Shape of the orbit (0 is round) | **0.425 ± 0.009** | 0.50 ± 0.03 |
| Distance from the star (Sun to Earth = 1) | 0.106 | 2.37 |
| Swing of the star (m/s) | 231 ± 6 | 257 |
| Radius | 1.09 Jupiters | unknown, it was not seen to cross |
| Tilt between the two orbits | | **21°** (13 to 31; 95%: 8 to 44) |

Star: 1.05 ± 0.06 Suns, about 5,700 K, magnitude 11.7. Ranges are 68% unless marked.

The outer companion sits right at 13 Jupiters, the usual line between a planet and a brown dwarf. We cannot say on which side it falls.

## Why it matters
Giant planets on orbits of 10 to 100 days often have oval orbits, and nobody is sure why. One idea is that a distant heavy companion bends them over time. A [study of 7 December 2026](https://arxiv.org/abs/2612.10883) (Dai, Wang and Li) found six such planets with a distant companion in the new Gaia data. All six have clearly oval orbits and, as far as Gaia can tell, a small tilt. A [Skydex post by SinatrasC](https://skydex.org/gaia-dr4-eccentric-warm-jupiter-outer-companions) of 19 December 2026 found the same link. TOI-4103 is in neither list, and it fits: same kind of planet, oval orbit, heavy distant companion.

It also adds something that Gaia alone cannot give. Gaia fixes only the smallest possible tilt. Here the shifted crossings limit the **true** tilt: crossed or opposite orbits are excluded.

**Did the companion, on its orbit of today, make the inner orbit oval? Probably not.** We followed 270 systems that fit the data for 400,000 years each, with relativity. The pull of the companion moves the shape of the inner orbit between about 0.36 and 0.46 and back in roughly 8,000 years. None of the 270 ever came near a round shape (the lowest was 0.27). So the oval shape is most likely older: a close encounter between planets, or a larger tilt or distance that has shrunk since. There is one way out. If the true tilt is at the upper edge of what the data allow (30 to 60 degrees), 14 of 60 systems do pass through a nearly round shape, and then the companion alone could explain it. (Tides are left out. `orbit_history.py` has the theory and its check against a direct simulation. An earlier version of this page gave a firmer answer from a weaker test.)

## How we know
1. **Gaia's orbit explains the speeds without being adjusted.** With the inner planet alone, 177 m/s of scatter is left. Subtract Gaia's orbit exactly as it stands in the archive, and 31 m/s is left. Of 600 random orbits with the same weight and inclination, 2 did as well. Positions alone cannot tell Gaia's orbit from its mirror twin, in which the star comes when it should go. The archive lists one of the two, and it is the one that fits: the twin leaves 330 m/s.
2. **The speeds alone find it too.** Without Gaia, 17 NEID nights want a companion of at least 12.3 (10.3 to 18.3) Jupiters on an orbit of 1,010 to 1,650 days. GPT-6.3 Astra, searching the NEID archive on its own, found this companion at 9.5 to 14 Jupiters before any of us had looked at Gaia.
3. **Our own fit of Gaia's 73 raw positions** gives 12.1 (10.2 to 14.6) Jupiters, so the archive's orbit is not a quirk of its software.
4. **A prediction written down first, and kept.** From Gaia and the speeds we predicted how the crossings of 2019 and 2020 should shift. Only then did we measure these 12 crossings. The prediction passed the rule that we had set: chi-square 5.8 for the predicted orbit against 13.4 for a regular clock, with all errors counted, where we had asked for a gap of at least 4 ([plans/](plans/)). On average the crossings were to come 1.24 minutes early and came 1.23 early. That match is partly luck: the measuring error is 0.33 minutes, and the clock that we compare with, set by the crossings of 2021 to 2024, is uncertain by another 0.68.
   **An outside survey saw the same shifts.** Kyle Pearson's automatic [Exoplanet Science Lab survey](https://github.com/pearsonkyle/Exoplanet-Science-Lab-data) had timed 33 crossings of this star in the TESS data with its own software in December 2026, without claiming anything from them. A regular clock fits its times badly (chi-square 56). The orbit from Gaia and the speeds, with no timing used, fits them well (30). None of 20,000 shuffles of its times gained as much.
5. **Speeds and crossing times together, without Gaia,** give 12.8 (10.7 to 16.5) Jupiters.
6. **The oval inner orbit shows in the crossing itself.** It is short. On a round orbit the star would need 2.55 ± 0.23 g/cm³, far too dense for a Sun-like star (the Sun has 1.41). On the oval orbit it comes out at 1.17 ± 0.11.
7. **A star in disguise?** A planet moves all colours alike, a hidden star does not. We measured blue and red light separately. The inner swing is 232 ± 5 m/s in blue and 231 ± 4 in red. The outer swing is 99 ± 2% and 101 ± 1% of the value in the table. The shape of the lines follows neither body (−2 ± 5 m/s and 0 ± 2%), a speckle image shows no neighbour down to 5 magnitudes at 1 arcsecond, and even and odd crossings are equally deep. Could it be a small star on an orbit seen almost from above? Gaia excludes that, because such a star would swing its host more than five times as far on the sky. The crossing times exclude it too: a companion of 74 Jupiters, the smallest star, fits them no better than no companion at all (chi-square 41 or more), and a heavier one far worse (85 at 108 Jupiters, against 15 for our orbit).
8. **A blind repeat gives the same system.** GPT-6.3 Astra got the speeds, Gaia's raw positions and the crossing times without the name of the star or our results, and wrote its own code:

| | Ours | Blind repeat |
|---|---|---|
| Inner planet (Jupiters) | 2.44 ± 0.13 | 2.47 (2.36 to 2.57) |
| Outer companion (Jupiters) | 12.8 (12.0 to 13.7) | 12.3 (11.5 to 13.1) |
| Outer orbit (days) | 1,295 ± 10 | 1,284 (1,269 to 1,298) |
| Shape, inner and outer | 0.425 and 0.50 | 0.426 and 0.503 |
| True tilt | 21° (13 to 31) | 21° (13 to 32) |

None of its 1,999 shuffles did as well as the real data, for the speeds and for the positions alike.

## When to look
The two bodies come close again around **27 November 2027**. The crossings should run about 1.4 minutes early in June and July 2027 and 1.1 minutes late at the end of November: a jump of 2.5 minutes within five months, which a good ground telescope can see. The dip is 1.1% deep, and from the northern half of the world the star never sets. `data/predicted_transits_2019_2028.csv` has every crossing. New speeds would test the orbit too: between January and late November 2027 the star's speed should fall by about 450 m/s.

## What is not settled
- **No astronomer has reviewed this.**
- **The speeds cover 363 days, 28% of the outer orbit.** Gaia covers more than one whole orbit, which is why the two together are so much tighter.
- **One NEID spectrum is left out.** The archive itself flags it. It lies 104 m/s below the orbit that fits the others, and we do not know why. It is also the only spectrum of 2024 from its program. With it, the scatter that remains is 24 m/s instead of 8, and the companion weighs 13.3 Jupiters.
- **The speeds of 2024 and of 2025 come from different observing programs.** If we allow a step between the two sets, the fit wants one of 66 ± 36 m/s, and the companion weighs 11.9 Jupiters.
- **Timing is the weakest of the three witnesses.** The shifts are about as large as the error of one crossing. All 30 together prefer the predicted orbit (chi-square 41 for a regular clock, 15 for the orbit), but a regular clock alone would look this bad in 1 of 20 cases.
- **Hiding nights and predicting them** worked well for spring 2025 (three nights missed by 10 m/s) but says little for 2024, where the prediction is loose.
- **Gaia's own orbit is a candidate, not a confirmed one** (5.4 times its error). It counts here because two other kinds of data follow it.
- The tilt assumes that the planet crosses just above or just below the middle of the star. We tried both.
- The weights rise and fall with the star's mass (5% for 0.08 Suns).
- This is the work of AI models: Claude Opus 5.6, and GPT-6.3 Astra for the first sight of the companion in the speeds. Gemini 4 Neon attacked the result and this page. It measured 18 of the crossings again with its own code and agrees with our times to 0.24 minutes. It also found three statements that were too strong, which are corrected above. Models working on the same data are not independent confirmation.

## Who did what before us
- **The crossing planet** was found by the TESS team. The public list [orbitlight](https://huggingface.co/datasets/phanerozoic/orbitlight) validated it statistically, and RAVEN (Lafarga and others, 2026) rated it a high-probability planet. orbitlight had also noticed that a round orbit does not fit the NEID speeds.
- **The outer orbit** was first published by the Gaia team, as the candidate Gaia-ASOI-00720. Several people have listed it since as a Gaia candidate at a TESS star.
- **Crossing times** of this star were first listed by Kyle Pearson's automatic survey (8 December 2026), which set no flag.
- **The NEID spectra** were taken for the teams of Thomas Beatty and Songhu Wang. They probably know this system and may have a paper under way.
- On 2 January 2027 we found no published weight for either body and no use of speeds or crossing times for the outer one (arXiv, NASA Exoplanet Archive, ExoFOP, exoplanet.eu, DataCite, GitHub, Hugging Face, Sciscape, Skydex). We claim no priority beyond that.

## Files
`python recheck.py` refits everything in less than a minute, with real gravity for the crossing times (needs numpy, pandas, scipy, rebound); `output.txt` is what we got. `figure.py` draws the picture. `orbit_history.py` follows the orbits over time. In `data/`: `neid_speeds.csv` (all 18 spectra, also in blue and red light, with the one we left out marked), `gaia_dr4_orbit.csv` (the archive row), `transits.csv` (30 crossing times), `draws_all_data.csv` (the final fit: use the column `weight`), `weights_by_method.csv`, `outside_times.csv` (the 33 crossings timed by the Exoplanet Science Lab survey), and the predicted crossings. `more/` has the scripts behind the other numbers, as we ran them.

## Data and credit
Gaia DR4 (ESA/Gaia/DPAC). NEID at the WIYN telescope, Kitt Peak, programs 2024A-380929, 2024A-945575, 2024B-308320 and 2025A-944383, from the NEID Archive at NExScI. TESS light curves (NASA) from MAST, sectors 18 to 86. ExoFOP (TESS Follow-up Observing Program). REBOUND by Hanno Rein and others, batman by Laura Kreidberg.
