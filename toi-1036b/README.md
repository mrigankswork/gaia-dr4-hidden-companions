# TOI-1036 b weighs about 29 Earths

1 January 2027. No professional astronomer has checked this yet.

TOI-1036 b is a known transiting planet with no published mass that we could find. The public HARPS velocities of its star give one: **28.6 ± 2.7 Earth masses**. With a radius of about 6.3 ± 0.3 Earths, its density is about 0.6 g/cm³, a little below Saturn's. The planet circles a star much like the Sun every 3.78 days.

![Velocity orbit and blind period search](../figures/toi1036b.png)

| | Value | Source |
|---|---|---|
| Period | 3.779521 days | Lafarga et al. 2026 (RAVEN) |
| Star's velocity swing K | **11.3 ± 1.0 m/s** | this work, 23 nights of HARPS |
| Planet mass | **28.6 ± 2.7 Earths** | this work |
| Eccentricity | below 0.10 (95%), with a prior that favours round orbits | this work |
| Planet radius | 6.3 ± 0.3 Earths (corrected, was 6.0) | radius ratio 0.0494 ± 0.0010 by Avi Agola, star radius 1.176 ± 0.059 Suns; see [size-check/](../size-check/) |
| Density | 0.62 (0.52 to 0.75) g/cm³ (corrected, was 0.72) | this work |
| Star | 1.06 ± 0.05 Suns, about 4.5 billion years old | PASTA III (Sun et al. 2026), mass error enlarged to 5% |

## What was known, and what is new

- **Not new: the planet.** TESS found the signal in 2019. [Lafarga et al. (2026)](https://arxiv.org/abs/2603.22597) validated it statistically and gave a radius of 6.29 ± 0.40 Earths. The NASA Exoplanet Archive lists no measured mass, only an estimate from the radius (32.5 Earths).
- **New, as far as we can tell: the measured mass.** We searched the NASA archive, ExoFOP, arXiv, OpenAlex, Zenodo, GitHub, Skydex and the full text of 14 papers. Three papers in the PASTA series study this star but give no planet mass. SIMBAD and VizieR did not answer, so an earlier value is possible.
- **Other teams are ahead of us on the telescope.** The HARPS spectra come from ESO programmes 106.216H and 108.21YY. ExoFOP also lists five nights with the PFS spectrograph in 2025. Those teams may have a better mass in preparation, and the discovery credit for the velocities is theirs.

## How it was measured

We took the nightly velocities from the public [HARPS RVBank](https://github.com/3fon3fonov/HARPS_RVBank) (Trifonov et al. 2020, Perdelwitz et al. 2024). The period and transit time were fixed to the TESS values, so the velocities could only choose the size of the swing and the shape of the orbit. The detection rule was written before we read any velocity: K at least 5 times its error, and at most 1 in 1,000 fits at wrong periods doing as well.

The same search covered all open TESS candidates with at least 6 nights in the bank. It recovered WASP-18 b, WASP-30 b and HD 89345 b as controls.

## Checks

| Check | Result |
|---|---|
| Size of the signal | K is 10.8 times its error |
| 10,000 fits at wrong periods | none fits as well |
| Blind period search, 1.3 to 60 days | best period 3.7791 days, the TESS period |
| Second velocity pipeline (ESO's own) | K = 11.1 ± 1.1 m/s |
| Leave out any one night | K stays between 10.7 and 11.6 m/s |
| First 10 nights, next 10 nights | 12.4 ± 1.3 and 10.3 ± 1.9 m/s |
| Line shape, line width and activity against velocity | no significant correlation (all p > 0.1) |
| Second AI model, separate code | 28.1 ± 3.7 Earths |
| Close companion stars | none seen in the published speckle images (Gemini, SOAR) down to about 6.7 magnitudes fainter |

## What could still be wrong

- The star's radius is uncertain: published values run from 1.08 to 1.18 Suns. The length of the dips favours the larger value, so we use 1.176. With 1.08 the planet would be 5.8 Earths wide and its density about 0.8.
- What is left after the orbit is removed correlates with the colour of the velocity signal (CRX, r = +0.53, p = 0.01, one of 10 such tests). Star spots may add a little to the 3 m/s of extra scatter.
- An unrelated star 2.1 magnitudes fainter lies 5.6″ away (Gaia). It is too far to enter the HARPS fibre, so the mass is safe, but TESS cannot separate the two. That star and a few others add 17 to 20% to the light. The radius ratio is corrected for this, and three separate fits agree (0.0490, 0.0492 and 0.0494).
- 23 nights are enough for a mass but not to exclude further planets.

## Run it

```
python3 toi-1036b/fit.py          # all numbers above, a few seconds
python3 toi-1036b/fit.py figure   # also draws the figure (needs matplotlib)
```

`harps_velocities.csv` holds the 23 HARPS RVBank rows for this star (bank name CD-415929).

## Credits

Based on observations collected at the European Southern Observatory under ESO programmes 106.216H.001 and 108.21YY.001. Velocities: HARPS RVBank, [Trifonov et al. (2020)](https://doi.org/10.1051/0004-6361/201936686) and Perdelwitz et al. (2024). Star: [PASTA I](https://arxiv.org/abs/2411.13825) and [PASTA III](https://arxiv.org/abs/2609.34417). Transits: NASA TESS and [RAVEN](https://arxiv.org/abs/2603.22597). Images and observing log: [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=146172354). Analysis by Mrigank with Claude (Anthropic) and GPT (OpenAI).
