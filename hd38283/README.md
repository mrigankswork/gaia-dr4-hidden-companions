# HD 38283 b: a planet listed since 2011 that HARPS does not see

HD 38283 is a bright, Sun-like star (V 6.7, 38 parsecs away). Since 2011 it has been listed with a giant planet of at least 0.34 Jupiters on a one-year orbit ([Tinney et al. 2011](https://iopscience.iop.org/article/10.1088/0004-637X/732/1/31/pdf)). The planet should swing its star by about 10 m/s. **In 25 public HARPS nights from 2016 to 2019, the swing at the published orbit is 0.6 ± 0.9 m/s.**

The original signal also follows the Earth's own motion around the Sun. That points to a yearly error in the older velocities, but it does not prove one. The discovery team looked for such an error and found none.

![Left: predicted and measured velocities at HARPS. Right: both telescopes against the Earth's motion](../figures/hd38283.png)

We say "not seen", not "does not exist". No professional astronomer has checked this. We are not astronomers; the analysis was done with AI models.

## The test

1. Fit only the old velocities, from the Anglo-Australian Telescope (AAT). Our fits give the published orbits back.
2. Let those fits predict the star's speed on the HARPS nights, with all their uncertainty.
3. Ask which explains the HARPS velocities better: that prediction, or no planet.

The table gives the natural log of (no planet : planet). Above 5 means that "no planet" explains the HARPS data at least 150 times better. In brackets is the lowest value when any one month of HARPS data is left out.

| Old data | Published model | HARPS, SERVAL velocities, 25 nights | HARPS, ESO pipeline, 17 nights |
|---|---|---|---|
| 52 velocities (Tinney et al. 2011) | one eccentric planet | 15.8 (11.4) | 13.3 (8.5) |
| | one circular planet | 13.5 (10.8) | 12.4 (8.6) |
| | two planets | 16.8 (12.7) | 12.4 (8.2) |
| 61 velocities ([Wittenmyer et al. 2013](https://arxiv.org/abs/1307.0894)) | one eccentric planet | 16.3 (11.6) | 12.9 (9.0) |
| | one circular planet | 13.7 (11.1) | 13.4 (9.2) |
| | two planets | 16.6 (11.3) | 9.9 (6.6) |

- **Would we have seen it?** We added the published planet to the real HARPS noise 300 times for each model. The test recognised it in 96 to 100% of them.
- **Scatter.** The AAT velocities scatter by 8.9 m/s, the HARPS ones by 3.2 m/s.
- **Another phase?** A circular planet with a period of 350 to 375 days and any phase would have to stay below 5 to 6 m/s, by the stricter of our two methods.

The sizes of the logs are approximate. Their sign is not in doubt.

## The likely cause

- The star is only 7 degrees from the pole of the Earth's orbit. The Earth's motion toward it stays within ± 3.8 km/s over the year.
- The AAT velocities follow that motion: 2.5 ± 0.25 m/s for every km/s (correlation 0.76). HARPS shows 0.2 ± 0.2.
- That single number explains the AAT velocities almost as well as the published circular orbit (BIC 287 against 285; lower is better, and no signal at all gives 336). The star's height in the sky does worse (324).
- It would not be the first case. HD 102365 b, a planet with a period of 122 days (a third of a year) from the same telescope and instrument, was seen ["only in the UCLES data"](https://arxiv.org/abs/2409.10679) by Harada et al. (2024). NASA has since removed it from its list. An [earlier study](https://arxiv.org/abs/2302.10310) had confirmed it with other telescopes included.

**Against this cause.** The discovery team knew that a one-year signal is suspicious, and took it seriously:

- They observed the star in the winter of 2010 as well, so that their data would cover the whole year.
- They saw no yearly signal in their other stars. That includes HD 39091, which is similar and only 7 degrees away.
- They found nothing unusual about this star that could upset the correction for the Earth's motion.

We cannot say what went wrong, if something did, because we have not looked at the raw AAT spectra. A real one-year planet would also follow the Earth's motion if its phase happened to match. What we can say is that the signal is missing from HARPS.

## What is new, and what is not

- **Not new:** the planet, its orbit and the AAT velocities. The team behind them kept the planet in [2013](https://arxiv.org/abs/1307.0894) and again in [2020](https://arxiv.org/abs/1912.01821), when they added five early HARPS nights to 67 AAT velocities and got 8.9 ± 1.6 m/s.
- **New, as far as we can find:** testing the orbit against HARPS alone, and the link with the Earth's motion. NASA lists the planet as confirmed, without a controversy flag.

We searched on 1 January 2027: NASA's archive, exoplanet.eu, arXiv, GitHub, Skydex, the web, and the titles of 43 papers that cite the discovery. We did not read most of those papers in full. Zenodo, SIMBAD and VizieR gave no usable answer.

## What could still be wrong

- HARPS has no data from the same 117 days of every year. A very stretched orbit with a different phase could hide there. Only the published orbit is excluded.
- This was not a blind test. We saw how little the HARPS velocities scatter before we wrote [RULES.md](RULES.md) (SHA-256 `0c5a46bf6f5c0c4a16d958fac18929c0d61297b54f4847cbbb7f2b1b2478f811`). All its rules were met.
- 28 of the 71 HARPS exposures have a wrong velocity in ESO's own pipeline, off by more than 130 km/s. SERVAL's velocities for them are fine in our checks, and we leave them out of the pipeline column.
- 25 nights is not many. A season of new velocities from any precise spectrograph would settle it.

## Second check

A second AI model (GPT-6.3) did the test again without seeing our numbers. It used its own code and measured its own velocities from the 71 public spectra. It got a swing of 0.99 ± 0.91 m/s with SERVAL's velocities and −0.52 ± 1.23 m/s with its own, and the same verdict for all three models. Two AI models agreeing on the same spectra is not independent confirmation. Its report is in [blind/](blind/).

## How we found it

We tested published planets against HARPS data taken after they were announced. Of the 105 with a clear answer, 102 are still there. This one came out undecided, one step short of our limit, so we looked closer. The whole test is in [../audit/](../audit/).

## Check it yourself

```
cd hd38283
python3 predict.py ecc tinney2011     # circ, ecc or two; tinney2011 or wittenmyer2013 (half a minute each)
python3 amplitude.py tinney2011       # the swing HARPS sees (after circ and ecc)
python3 cause.py                      # Earth's motion, height in the sky, season
python3 figure.py                     # the figure (after circ with wittenmyer2013)
```

Needs numpy, pandas, scipy, astropy and matplotlib. Our own output is in `logs/`.

| File | Content |
|---|---|
| `aat_tinney2011.csv` | the 52 AAT velocities in Table 2 of the discovery paper |
| `aat_wittenmyer2013.csv` | the 61 AAT velocities in Table 7 of Wittenmyer et al. 2013 |
| `harps.csv` | the 71 HARPS exposures of this star in RVBank |
| `blind/spec.csv` | the second model's own velocities from the same spectra (column `own`) |

## Credits

- HARPS velocities: [RVBank v2](https://github.com/3fon3fonov/HARPS_RVBank) ([Trifonov et al. 2020](https://arxiv.org/abs/2001.05942), [Perdelwitz et al. 2024](https://arxiv.org/abs/2311.12438)).
- Based on observations collected at the European Southern Observatory under ESO programmes 097.C-0090(A), 0100.C-0414(A, B), 0101.C-0232(A, C), 0102.C-0338(A, B, C) and 60.A-9700(G).
- AAT velocities: the Anglo-Australian Planet Search, from the two papers above.
