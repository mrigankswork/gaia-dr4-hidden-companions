# HD 108236 b and c: the same mass, built differently

HD 108236 (TOI-1233, TIC 260647166) is a bright, Sun-like star (V 9.25, 65 parsecs away) with five known transiting planets. Public velocities from three telescopes show that its two inner planets have **the same mass, 4.7 and 4.8 Earths**. Planet b is as dense as rock. Planet c is a third wider, so it must hold a lot of light material: a thin hydrogen layer or a great deal of water.

![Velocities folded on both orbits, and both planets by mass and size](../figures/hd108236.png)

| | K (m/s) | Mass (Earths) | Radius (Earths), [Hoyer et al. 2022](https://arxiv.org/abs/2210.08912) | Density (g/cm³) |
|---|---|---|---|---|
| **b**, 3.80 days | 2.10 ± 0.16 | **4.67 ± 0.40** | 1.587 ± 0.028 | 6.4 ± 0.6 |
| **c**, 6.20 days | 1.83 ± 0.22 | **4.78 ± 0.62** | 2.122 ± 0.025 | 2.8 ± 0.4 |
| d, 14.2 days | 0.56 ± 0.45 | below 4.5 (95%) | 2.629 ± 0.031 | below 1.4 |
| e, 19.6 days | 1.40 ± 0.56 | below 8.9 (95%) | 3.008 ± 0.032 | |
| f, 29.5 days | 0.46 ± 0.46 | below 5.4 (95%) | 1.89 ± 0.04 | |

K is the speed at which the planet swings its star back and forth. Its error is the larger of the fit's own error and the spread found at 4,000 wrong orbits.

No professional astronomer has checked this. We are not astronomers; the analysis was done with AI models.

## Why it is interesting

Small planets come in two sizes with a gap in between, near 1.8 Earth radii. One explanation is that the ones close to their star lost their air. These two planets share a star and an age, and now also a mass. The clear difference is that b gets 1.9 times as much light as c. That is what the explanation predicts, but one pair cannot prove it: the planets could also have been born different.

- **b** fits an Earth-like mix of rock and iron (1.6 sigma larger) or pure rock.
- **c** is 8 sigma too large for pure rock. About 0.8% hydrogen by weight on an Earth-like core would do, and so would a planet that is about half water. Density alone cannot tell these apart.
- In NASA's archive we found three similar pairs with well-measured masses: Kepler-80, K2-38 and TOI-178. Their stars have V 15, 11.3 and 12.0. The list depends on the cuts we chose.

## What is new, and what is not

- **Not new:** the planets ([Daylan et al. 2021](https://arxiv.org/abs/2004.11314), [Bonfanti et al. 2021](https://arxiv.org/abs/2101.00663)), their sizes and orbits, and the first rough masses. [Teske et al. (2021)](https://arxiv.org/abs/2011.11560) got 4.3 ± 1.5 and 4.0 ± 1.8 Earths for b and c from 33 velocities. Hoyer et al. (2022) got 3.6 and 5.1 from the same data and called them "only indicative".
- **New, as far as we can find:** masses above 5 sigma, which show that b and c weigh the same but are not made of the same things. We reached them by combining those 33 velocities with 209 public ESO spectra that nobody seems to have published masses from.
- **Disagrees with:** a model of how the planets' air evolved, which predicted 8.9 ± 0.7 Earths and an Earth-like density for c (Bonfanti et al. 2021), and the early velocity masses for e (19.1 ± 3.9 and 13.6 ± 3.0 Earths), which lie above our limit.

We searched on 31 December 2026 and 1 January 2027: NASA's archive, exoplanet.eu, ExoFOP, arXiv, the papers citing the three discovery papers, Zenodo, GitHub, Skydex and the web. The [ESPRESSO team's 2026 overview](https://arxiv.org/abs/2605.27002) lists the star without masses. OpenAlex and DACE did not answer, so they were not checked. **The teams that took the spectra may have their own masses in preparation.**

## The rules, and the one that failed

We wrote [RULES.md](RULES.md) before measuring any HARPS velocity (SHA-256 `33f972ba28f6f0ff9dc38ab14e21c927a9f2d02db0ad0c2684e26a817e2071ee`). It was kept on our computer and is published only now, so you have to take our word for the date.

| Rule | b | c |
|---|---|---|
| 1. K at least 4 times its error | 13 | 8 |
| 2. HARPS alone and ESPRESSO alone agree within 2.5 sigma | 2.17 ± 0.22 and 1.94 ± 0.32 | 1.57 ± 0.24 and 2.77 ± 0.52 (2.1 sigma apart) |
| 3. First and second half agree | 2.03 and 2.17 | 1.97 and 1.65 |
| 4. Same answer from two noise models and two ways to get velocities | 1.97 to 2.29 | 1.68 to 1.99 |
| 5. At most 1 in 1,000 random transit times fits as well | **failed: 1.0%** | **failed: 5.9%** |

Rule 5 was a mistake. Times right beside the true one always fit about as well, so no real planet could pass. After seeing the data we replaced it with what it was meant to test. None of 4,000 orbits with a wrong period and a wrong time fits as well, for either planet. With the transit time left free, the velocities put it 0.7 ± 1.1 hours (b) and 3.9 ± 2.4 hours (c) from the real one.

Planets d, e and f fail rule 1, so we give limits only. The period of e is also close to the star's 22-day spot rhythm.

## Other checks

- **Third telescope.** We added the PFS velocities after the HARPS and ESPRESSO fit. Alone they give 1.86 ± 0.28 (b) and 1.94 ± 0.35 (c).
- **Search without the transits.** The two strongest periods are 3.795 and 6.204 days. The noise model used there had been fitted with the planets included. With no model for spots (HARPS and ESPRESSO only), b is still first, but c comes fourth, after two peaks near 22 and 10.6 days that we put down to spots.
- **Colour and line shape.** ESPRESSO's blue and red halves agree (b 1.8 and 2.5, c 2.6 and 2.4, each ± 0.5). Line width and slant show nothing at either period.
- **Leaving out data.** Without any one season or telescope, and in odd or even nights, b stays between 1.96 and 2.67 and c between 1.47 and 1.98 (HARPS and ESPRESSO only).
- **Blind repeat.** A second AI model (GPT-6.3) worked from the raw files with its own code and without our numbers. It got 4.76 ± 0.39 and 4.69 ± 0.55 Earths, and also found only b and c. Two AI models agreeing on the same data is not independent confirmation. Its report is in [blind/](blind/).
- **Control.** The same ESPRESSO method gives 2.42 ± 0.43 m/s for TOI-262 b. The ESPRESSO team lists 2.01 ± 0.20.

## What could still be wrong

- Spots move the star's speed by about 3 m/s, more than either planet. The result depends on modelling them, although both planets also pass without a spot model.
- We assumed circular orbits. Letting them be slightly eccentric moves both values by less than 0.05 m/s.
- HARPS and ESPRESSO differ by 2.1 sigma on planet c.
- The composition uses simple published formulas, not a full interior model.

## Check it yourself

```
python3 hd108236/fit.py main     # all fits (about a minute)
python3 hd108236/fit.py checks   # wrong orbits, rule 5, masses and limits
python3 hd108236/fit.py alt      # other noise model, other velocities, halves
python3 hd108236/fit.py free     # search without the transits
python3 hd108236/figure.py
```

| File | Content |
|---|---|
| `harps_template.csv`, `harps_linelist.csv` | velocities from 158 HARPS spectra, measured two ways with [`survey/`](../survey/) |
| `espresso.csv` | velocities from 51 ESPRESSO spectra, ours and ESO's, made by `espresso_velocities.py` |
| `pfs_teske2021.csv` | 33 velocities published by Teske et al. (2021) |

The fit uses 239 of these 242 velocities. It leaves out two very noisy exposures (one HARPS, one ESPRESSO) and the only ESPRESSO exposure from 2023, which has no others near it to set its zero point.

## Credits

Spectra from the ESO Science Archive: HARPS programmes 1102.C-0249 (Armstrong), 1102.C-0923 and 106.21TJ.001 (Gandolfi); ESPRESSO programmes 113.26VA.001 (Wilson), 1104.C-0350 and 110.24CD.003 (Pepe), and 115.27WY.001 (Zak). PFS velocities: Teske et al. (2021), through VizieR. Transits: NASA TESS and ESA CHEOPS. Star: 0.869 ± 0.05 Suns (Bonfanti et al. 2021). Rock curves after Zeng et al. (2019), hydrogen layer after Lopez & Fortney (2014).
