# GJ 3822 b: a planet suggested in 2019 shows up in a second telescope

GJ 3822 is a red dwarf star 66 light-years away. In 2019 Mikko Tuomi and colleagues listed a possible planet there, from 66 nights with the HARPS spectrograph in Chile. They could say only that one orbit takes between 514 and 778 days, and that the planet weighs at least 11 to 67 Earths. No later survey confirmed it.

**A second telescope has the same signal.** We measured the star's speed on 153 nights in the public archive of HARPS-N in the Canary Islands. They show a swing of 7.5 ± 1.0 m/s every 642 days. HARPS alone gives 6.3 ± 1.4 m/s every 619 days. We read this as a confirmation of the planet. Together, over 15 years:

![Fifteen years of speeds with one orbit, both telescopes folded, the strength in each part of the data, and made-up stars without a planet](GJ-3822.png)

| | Value | 68% range |
|---|---|---|
| One orbit | **632 days** (1.73 years) | 628 to 638 |
| Smallest possible weight | **64 Earths** (two thirds of Saturn) | 55 to 73 |
| Largest possible weight (Gaia) | **165 Earths** (0.52 Jupiters) | 99.7% limit |
| Swing of the star | 7.1 m/s | 6.2 to 8.0 |
| Distance from the star (Sun to Earth = 1) | 1.20 | 1.16 to 1.24 |
| Shape of the orbit (0 is round) | not settled: round is allowed | below 0.44 (95%) |

Star: 0.58 ± 0.06 Suns. The planet is far too cold for liquid water, about −150 °C if it has no heat of its own.

## How we know
**1. Two telescopes, different years.** The claim of 2019 rests only on HARPS (2008 to 2013). HARPS-N observed from 2013 to 2023. We asked one narrow question of HARPS-N: is there a signal inside the range published in 2019? We made 3,200 sets of speeds with the star's spots and no planet, for the same nights, and treated them exactly like the real ones. None of them came as far as the real data (gain 17.6, best made-up set 12.8).

**2. Both together, any period from 100 to 2,500 days.** None of 3,150 made-up sets reached the real gain of 21.3. The best got 17.2.

**3. It is equally strong everywhere.** Compared with the joint orbit, the strength is 0.89 ± 0.10 in HARPS, 1.10 ± 0.13 in the first half of HARPS-N and 0.95 ± 0.15 in the second half.

**4. Every colour agrees.** Blue light alone gives 0.90 ± 0.13, green 0.97 ± 0.13 and red 1.08 ± 0.10. Spots usually change with colour. A planet does not.

**5. The star does not do it.** The width, lopsidedness and depth of the lines and the light of hydrogen, calcium and sodium show no peak near 632 days that stands out from chance. The activity cycle published for this star lasts about 12.7 years.

**6. It is not a heavy object seen from above.** That would pull the star sideways, and Gaia would see it. Gaia's 59 visits show no such wobble. They limit the true weight to 165 Earths (99.7%), or 118 (95%).

**7. A blind check.** Gemini 4 Neon got the data without the name of the star or our results, and wrote its own code and its own pass marks. Its verdict is "real planet": 633 ± 5 days, 7.0 ± 0.9 m/s, 65 ± 9 Earths, and below 0.48 Jupiters (99.7%) from Gaia. [Its report](blind-check.md) also makes the best case against the planet (see below).

## Two other planets suggested at this star
- **25.15 days: not seen.** In 2022 the HADES team listed a planet candidate of 20.9 Earths, with a paper to follow. It should swing the star by 6.6 m/s. With all the nights we find 0.6 ± 0.5 m/s. When we add such a planet to the data, we find it every time.
- **18.26 days: most likely the star itself.** The star turns once in 18.3 days, and its hydrogen light varies with the same period in both telescopes. Others have said this before us.

## What is not settled
- **No astronomer has reviewed this.**
- **One test failed.** We fitted one oval orbit to HARPS alone and asked whether it predicts HARPS-N. It does not: with so few nights, HARPS alone prefers a wrong, very oval orbit of 675 days. The other way round works: the orbit from HARPS-N fits HARPS in all 400 tries.
- **One noise test just missed its mark.** In a stricter version we counted the planet itself as noise. Then about 1 in 580 made-up sets reached the real score. We had asked for fewer than 1 in 1,000. In an earlier version, one of three noise recipes, with spots fading more slowly than this star allows, reached it in 5 of 400. We then wrote the final test (points 1 and 2), which fits the noise again each time, and ran it once. You can judge from [rules/](rules/) whether that was fair.
- **The best case against it** is a magnetic cycle of the star that stays in step for 15 years. The blind check saw three mild hints of one: the swing grows slightly toward red light (2.3 errors), the speeds of some HARPS-N nights follow the width of the lines, and hydrogen light in HARPS-N has a little power near 635 days. None of them is strong, and a cycle that regular would be very unusual. Speeds in infrared light would settle it.
- **HARPS cannot predict the phase.** It fixes the period to ±44 days, which is too loose after nine years. So the two telescopes agree on period and swing, but their timing is only a weak test.
- **We noticed the star first and the claim of 2019 second.** It was the best new signal among about 100 stars in our search of the HARPS-N archive. Point 2 does not count those other stars.
- The shape of the orbit depends on how the spots are described. Without spots in the model the orbit looks oval (0.4) and the weight is 71 Earths.
- The HARPS-N speeds come from the observatory's own line profiles. A finer method (template matching) could do better.
- AI models working on the same data are not independent confirmation.

## When to look
**Between February and July 2027 the star should become about 8 m/s slower** (68% range: 6 to 10). By July 2028 it should be about 12 m/s faster again (9 to 14). A good spectrograph needs a few weeks of nights at each date, because the spots move the speed by about 5 m/s.

## Who did what before us
- **The planet was first suggested by Tuomi et al. 2019** ([arXiv:1906.04644](https://arxiv.org/abs/1906.04644)), from HARPS.
- **The HARPS-N spectra** were taken mainly by the HADES team (Affer, Maldonado, Micela, Perger, Pinamonti, Suárez Mascareño and others). Their survey ([arXiv:2203.04648](https://arxiv.org/abs/2203.04648)) gives the star's mass and the 25-day candidate. The rotation and the long cycle are from [arXiv:1712.07375](https://arxiv.org/abs/1712.07375). They may be writing their own paper.
- **HARPS speeds:** HARPS-RVBank by Trifonov et al. ([arXiv:2001.05942](https://arxiv.org/abs/2001.05942)) and Perdelwitz et al. ([arXiv:2311.12438](https://arxiv.org/abs/2311.12438)).
- A post on Sciscape ("The fixed 673-day orbit of GJ 3822 increases residual scatter in 46 later HARPS-N nights") tested one very oval orbit from a catalogue on a part of the HARPS-N nights. That orbit failed, and the post notes that a round one does better. The Hybrasil catalogue on GitHub rated the planet "ambiguous".
- **What is new here, as far as we can find:** the signal in the HARPS-N nights, the joint orbit, the colour test, the limit from Gaia, and the test of the 25-day candidate.

## Files
`recheck.py` recomputes the main numbers from `data/speeds.csv` in about ten seconds ([output.txt](output.txt)). `data/made-up-sets.csv` has every result of points 1 and 2. `code/` has the scripts as we ran them. They need the public files of both archives. `rules/` has the tests as we wrote them down before running them, with the results that missed. The times in there are our own. Nobody outside has confirmed them.

Data: HARPS-N at the Telescopio Nazionale Galileo (INAF, public archive), ESO HARPS, ESA Gaia DR4. This work was done by Mrigank with AI models: Claude Opus 5.6 (search, measurement, tests, text) and Gemini 4 Neon (blind check).
