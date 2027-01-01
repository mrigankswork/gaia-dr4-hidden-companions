# Three planet sizes, checked and corrected

1 January 2027. No professional astronomer has checked this yet.

Avi Agola ([@Phytonking](https://github.com/Phytonking), with Claude) re-measured our planets on Skydex. The masses held up. Three planets came out wider than we had said. We checked each one with our own fit of the TESS dips before changing anything, and all three corrections hold.

| planet | we said | Avi Agola | our own check | density now (g/cm³) | density before |
|---|---|---|---|---|---|
| TOI-1036 b | 6.0 ± 0.3 Earths | 6.35 ± 0.34 | 6.3 ± 0.3 | 0.62 (0.52 to 0.75) | 0.72 |
| TOI-2357.01 | 11.95 ± 0.59 | 12.9 (12.3 to 13.4) | 12.9 (12.4 to 13.4) | 0.15 (0.13 to 0.18) | 0.19 |
| TOI-3185.01 | 15.4 ± 1.5 | 17.6 (16.9 to 18.2) | 17.9 (17.3 to 18.6) | 0.30 (0.27 to 0.35) | 0.45 |

The masses did not change. We now use Avi Agola's ratios of planet to star width in our own calculation.

## Why each one changed

- **TOI-1036 b: the star.** Published widths of this star run from 1.08 to 1.18 Suns, and we had used 1.13. The dips last too long for the small value. Without using any star size, our fit gives a star density of 0.55 (0.47 to 0.61) times the Sun's. A star 1.18 Suns wide has 0.65, and one 1.08 Suns wide has 0.84. The dips are also diluted: 17 to 20% of the light in the TESS aperture comes from other stars. The ratio we had used (0.0490, from Lafarga et al. 2026) agrees with both corrected fits (0.0492 and 0.0494), so this was not the cause.
- **TOI-2357.01: the path of the planet.** It crosses the star off-centre, where the star is dimmer, so it has to be wider to hide the same light. This is the least certain of the three. If we leave the star's density out, the fit gives 12.6 (12.1 to 13.2) Earths. Avi Agola gets 12.3 (11.6 to 12.9) that way, which also agrees with our old value.
- **TOI-3185.01: the distance.** The TESS catalogue puts the star at 555 parsecs. Gaia DR4 gives 641 (parallax 1.5605 ± 0.0086 mas), so the star is bigger, 2.20 ± 0.06 Suns, and so is its planet.

## What can still move the sizes

We used the light curves that NASA corrects for other stars' light. MIT's quick-look light curves (QLP) give smaller planets with the same fit: 6.1, 12.2 and 16.6 Earths. We trust the NASA ones more. Avi Agola's own light curves agree with them, and dips planted in those came back at the right size. But it shows that the choice of light curve alone can move a radius by 4 to 7%.

## Run it

```
cd size-check
python3 get.py 146172354 124206468 363661031   # downloads the TESS light curves from MAST
python3 fit.py 1036            # uses the star's density
python3 fit.py 1036 free       # dips alone
python3 fit.py 1036 QLP        # the quick-look light curves
```

Needs numpy, scipy and astropy. `results.txt` has our output. Avi Agola's work: [TOI-1036 b](https://github.com/dexes-org/skydex/blob/main/findings/followups/toi-1036-b-mass/other-stars-hide-part-of-the-dips.md), [TOI-2357.01](https://github.com/dexes-org/skydex/blob/main/findings/followups/toi-2357-puffy-planet-mass/own-dip-fit-makes-the-planet-puffier.md), [TOI-3185.01](https://github.com/dexes-org/skydex/blob/main/findings/followups/toi-3185-toi-2526-two-giants-weighed/new-gaia-distance-makes-toi-3185-bigger.md).
