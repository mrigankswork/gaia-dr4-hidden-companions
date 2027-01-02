# TOI-1260: public Keck spectra support Gaia's doubted outer giant

TOI-1260 is an orange dwarf star 240 light-years away in Ursa Major. Three small planets cross it, every 3, 7 and 17 days. In December 2026 the Gaia team listed a possible fourth body much farther out: a giant planet on an orbit of about 4.3 years. But the team also wrote that it "could possibly be spurious, pending additional observations", because the star's known speeds showed no trend.

**We found that speeds able to test it were already public.** The Keck telescope took spectra of this star on three nights in 2025, for another purpose. Between 7 March and 18 May 2025 the star's speed rose by **82 ± 20 m/s**. On 29 June it was still high (+63 ± 20 m/s). Six quiet stars, measured the same way across the same months, changed by 27 m/s at most. One orbit fits Gaia's positions, Keck's speeds and the older speeds from 2020 together.

This supports the planet. It does not prove it. A few new speeds in spring 2027 would.

![The jump in every colour, the quiet stars next to it, Gaia's forecast, and the joint orbit](TOI-1260.png)

## The outer planet, if it is real

| | Value | 68% range |
|---|---|---|
| Weight | **2.9 Jupiters** | 2.6 to 3.3 (95%: 2.2 to 3.9) |
| One orbit | **1,547 days** (4.2 years) | 1,509 to 1,602 |
| Shape of the orbit (0 is round) | **0.54** | 0.41 to 0.64 |
| Distance from the star (Sun to Earth = 1) | 2.3, closest 1.1 | 2.2 to 2.4, closest 0.8 to 1.4 |
| Swing of the star | 80 m/s | 66 to 96 |
| Tilt of the orbit (90° is edge-on) | 88° | 82 to 94 |

Star: 0.67 ± 0.06 Suns. The three inner planets are edge-on too, so the whole system may be flat. We cannot prove that, because their directions on the sky are unknown.

## When to look
**In spring 2027 the star should move about 125 m/s slower than on 18 May 2025** (68% range: 50 to 169). Any good spectrograph in the north can see that. If the star is not slower, this result is wrong. The next closest approach is around September 2029.

## How we know
**1. Every colour shows the same jump.** We measured separate strips of the spectrum between 4,900 and 6,900 Å. Star spots usually change with colour. A real motion does not.

| Change, 7 March to 18 May 2025 (m/s) | 4,900 to 5,350 Å | 5,350 to 5,900 Å | 6,000 to 6,900 Å |
|---|---|---|---|
| TOI-1260, as measured | +97 ± 7 | +105 ± 6 | +99 ± 8 |
| The Sun, same spectrograph, same two days | +14 ± 1 | +17 ± 2 | −3 ± 2 |
| TOI-1260, minus the Sun and the three inner planets (8.5) | +75 | +79 | +94 |

**2. The instrument did not do it, as far as we can tell.** This is the weakest point, so we tested it hardest. Keck opened the spectrograph for service between our March and May nights, and its wavelength lamps had trouble from May to August 2025. Keck says that this leaves errors of about 10 m/s over a few months. So we measured quiet stars across the same gap. Two of them are about as cool as TOI-1260 or cooler, and one is nearly as faint.

| Quiet star | Gap in 2025 | Change minus the Sun's (m/s) |
|---|---|---|
| GJ 380 (orange-red dwarf) | February to May | −4 |
| | February to June | +17 |
| GJ 414 B (red dwarf) | February to May | −4 |
| TOI-1184 (orange dwarf, 2.4 times brighter than TOI-1260) | February to May | −9 |
| | February to June | +6 |
| HD 166620 (orange dwarf) | February to June | +27 |
| **TOI-1260** | **March to May** | **+82** |

Their scatter is 14 m/s. It is included in the ±20. Two more changed by similar amounts: HD 127334 (+24, February to May) and HD 9407 (+10, February to June). A last one, HD 32147, shows that the night of 7 March itself was normal (within 3 m/s of the Sun). With the cool stars as the zero point in place of the Sun, the jump by May is +87.

**3. Spots are too weak.** In 2020 the star's speed stayed within 33 m/s for five months, with planets and spots included.

**4. Lines kept their shape.** Their width and lopsidedness are the same in March and June. The spectrograph splits the star's light into three parts, and each part shows the jump. The blind repeat (point 6) was less sure: it could not rule out a small change in the shape of the lines.

**5. Gaia pays almost nothing.** With Keck's speeds added, the fit to Gaia's 106 positions hardly gets worse (chi-square up by about 1).

**6. A blind repeat agrees.** GPT-6.3 Astra got the spectra without the name of the star or our results and wrote its own code. It found +71 ± 20 m/s by May and +107 ± 30 by June, and then, with Gaia's positions, 3.2 Jupiters, 1,540 days and shape 0.61. [Its report](blind-check.md) also lists what it could not rule out.

**How strong is this?** Against "the star did not change its speed", the odds favour Gaia's orbit by about 180 to 1. They fall to about 5 to 1 if the true error is ±30 instead of ±20. The blind repeat gives about 2,500 to 1, and 3 to 1 if its errors are doubled.

## What is not settled
- **No astronomer has reviewed this.**
- **The jump crosses the service of the instrument.** All of the change lies between March and May, across the service. May and June, both after it, agree with each other. If the service shifted this one star by 80 m/s, and none of the quiet stars, we would be fooled. And if the fit is allowed a free shift of any size there, the speeds say nothing.
- **Our first rule was not met.** Before measuring any speed we wrote down what would count as support ([rules/PLAN.md](rules/PLAN.md)). One condition was that two standard stars stay within 8 m/s. HD 127334 did not. We then wrote three more rules, each before we had measured the new stars it relies on: the Sun on the same days ([AMEND1](rules/AMEND1.md)), a faint star ([AMEND2](rules/AMEND2.md)) and cool stars across the service ([AMEND3](rules/AMEND3.md)). Those were met. So this is not a clean pass of a rule fixed in advance. All four are here so that you can judge.
- **The jump is larger than Gaia alone had led us to expect.** Gaia's forecast was below 61 m/s in 95% of cases, and only about 1.5% of forecasts reach 82. The joint orbit settles at 43 m/s (22 to 70) between March and May, about two error bars below what Keck shows.
- **Three nights, one of them with a single short exposure.** The speeds alone do not give an orbit. They test Gaia's.
- **Light beyond 7,400 Å is left out.** There the star seems to jump less (10 to 70 m/s). But in the same strips the Sun and the standard stars also disagree with themselves, by up to 180 m/s. We made this choice after seeing all the numbers. With that light included, the red camera still gives about 54 to 64 m/s.
- **One test gave no answer.** Lines from oxygen in Earth's air, in the star's own spectra, could show an instrument shift directly. Our version of this test also failed on a quiet star, so it says nothing either way.
- **All three nights were nights when an inner planet crossed the star.** That changes the speed by 1 to 2 m/s at most.
- A note from 2020 on ExoFOP calls the star "possibly" double-lined. We see single, steady lines in the Keck spectra.
- The weight rises and falls with the star's mass.
- AI models working on the same data are not independent confirmation.

## Who did what before us
- **The three inner planets:** Georgieva et al. 2021 ([arXiv:2104.05653](https://arxiv.org/abs/2104.05653)) and Lam et al. 2023 ([arXiv:2212.04307](https://arxiv.org/abs/2212.04307)). The speeds of 2020 are theirs (HARPS-N).
- **The outer planet was found by the Gaia team** as the candidate Gaia-ASOI-00114 ([arXiv:2612.15775](https://arxiv.org/abs/2612.15775), [arXiv:2612.06171](https://arxiv.org/abs/2612.06171)). Other groups have used Gaia's orbit since: Masuda ([2612.07913](https://arxiv.org/abs/2612.07913)), Dai, Wang and Li ([2612.10883](https://arxiv.org/abs/2612.10883)), Lammers, Espinoza-Retamal and Winn ([2612.15481](https://arxiv.org/abs/2612.15481)), Liu, Hu and Zhu ([2612.39291](https://arxiv.org/abs/2612.39291)), and Claire Wang (Sciscape, 4 December 2026).
- **Richard Atkinson** refitted Gaia's positions, showed that the 2020 speeds cannot decide, and wrote that new speeds would ([Skydex, December 2026](https://skydex.org/gaia-dr4-known-planet-hosts-census)).
- **The Keck spectra** were taken by the teams of Andrew Howard (program C201, March and May) and Theron Carmichael (program H383, June). They may be writing their own papers.
- **What is new here, as far as we can find:** the speed measurement from Keck, and the joint orbit and weight.

## Files
`recheck.py` recomputes the main numbers from `data/` in a second ([output.txt](output.txt)). `data/orders.csv` has the change in every strip for the star, the Sun and the quiet stars. `code/` has the measurement (`rvm.py`, which needs the public KPF L1 files in `code/l1/`), the air-line mask and the joint fit. `data/gaia-positions.csv` has Gaia's 106 positions, averaged per visit. The times in `rules/` are our own. Nobody outside has confirmed them.

Data: Keck Observatory Archive (KPF, reduced spectra), ESA Gaia DR4. The Keck Observatory Archive is run by the W. M. Keck Observatory and the NASA Exoplanet Science Institute. This work was done by Mrigank with AI models: Claude Opus 5.6 (measurement, fit, text), GPT-6.3 Astra (blind repeat), Gemini 4 Neon (search for earlier claims, attack).
