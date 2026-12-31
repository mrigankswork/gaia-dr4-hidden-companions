# Batch 2 results: 18 predictions, scored

1 January 2027. The predictions, rules and code were pushed at 19:22 UTC on 31 December 2026 (commit `13b2569`). The ESO spectra were downloaded after that. No professional astronomer has checked this yet.

## Score

| | Confirmed | Refuted | Undecided | Not testable |
|---|---|---|---|---|
| **First measurement, by the rules as pushed** | **10** | **7** | 0 | 1 |
| Second measurement, by another AI model that saw no prediction | 14 | 3 | 1 | 0 |

The first line is the official score. The two measurements agree to about 0.3 km/s wherever the star has sharp lines. They differ on five stars, and we looked for the reasons **after** seeing the score:

- **TOI-6852 and TOI-3490** (first: refuted). Three of their spectra have line strengths that do not match the other spectra of the same star. The second measurer rejected them without knowing any prediction. They may show a different star. Without them both stars pass. The fourth such spectrum belongs to TIC 142111219, which is refuted either way. All four are in `excluded.csv`.
- **TOI-407, TOI-2463 and TOI-4505** (first: refuted, not testable, refuted). These stars spin fast, and our line fit failed on their broad lines. The second measurer used a method suited to broad lines.

These reasons are plausible, but they came after the test. Count them as weaker evidence than a prediction that passed directly. In the 10 stars confirmed at first pass, 43 of 61 velocities (70%) fell in the predicted 68% range and 56 (92%) in the 95% range.

![Predictions and measurements](../figures/batch2_test.png)

TOI-407 and TOI-4505 are not drawn. For TOI-2463 and TOI-4768 only the second measurement is drawn, because our line fit failed.

## Stars whose companion was confirmed

Masses come from the Gaia and ESO velocities together, without the four excluded spectra. They assume the TESS Input Catalog mass for the bright star, with a 12% error. A planet has at most about 13 Jupiter masses, a brown dwarf about 13 to 80, and a star more than that. Radii are left out because we fitted only the dip of TOI-6618.

| Star | Period (days) | Eccentricity | Companion (Jupiters) | ESO spectra | First / second verdict | Earlier public fits that we know of |
|---|---|---|---|---|---|---|
| **TOI-6618** | 35.789 | 0.27 | **38.8 ± 3.6** | 12 | confirmed / confirmed | Munim, Gaia only: 46 ± 12, "not verified"; Semedo: below 78 |
| TOI-6852 | 16.738 | 0.09 | 66.2 ± 5.2 | 6 | refuted / confirmed | Gaia DR4 orbit; Munim 59.7 ± 12.5; Canli; Stinga (at least 85); transit-trials |
| TIC 53938271 | 15.291 | 0.09 | 69.3 ± 8.5 | 3 | confirmed / confirmed | none found |
| TOI-3490 | 9.132 | 0.26 | 75.9 ± 6.1 | 7 | refuted / confirmed | Munim: 87 ± 20, "not verified"; Badul: signal, no mass |
| TOI-4820 | 27.136 | 0.17 | 89.0 ± 7.1 | 4 | confirmed / confirmed | Munim: 78.9, verified; Semedo: 80 (49 to 117) |
| TOI-4246 | 12.886 | 0.25 | 95.5 ± 17.5 | 3 | confirmed / confirmed | Munim: 108 ± 30, "not verified" |
| TOI-2219 | 10.169 | 0.26 | 95.9 ± 7.5 | 8 | confirmed / confirmed | Munim: 123 ± 64, "not verified" |
| TOI-3100 | 3.291 | 0.01 | 124.5 ± 9.6 | 10 | confirmed / confirmed | Semedo: 189 (112 to 282) |
| TOI-2705 | 18.011 | 0.50 | 125.0 ± 13.3 | 4 | confirmed / confirmed | Munim: 61 ± 26, "not verified" |
| TOI-4196 | 3.126 | 0.07 | 128.2 ± 14.5 | 3 | confirmed / confirmed | Badul: at least 128; Munim: 141 ± 26, verified; Semedo: 145 (90 to 209) |
| TOI-3000 | 5.208 | 0.06 | 130.9 ± 10.2 | 10 | confirmed / confirmed | Munim: 122 ± 35, "not verified" |
| TIC 39017649 | 14.518 | 0.23 | 138.0 ± 10.9 | 4 | confirmed / confirmed | none found |

All of these were public planet candidates. TIC 53938271 is a "high-probability planet" in [Lafarga et al. (2026)](https://arxiv.org/abs/2603.22597).

What is new here is the ground velocity test, and for most of these stars a tighter mass. The teams that took the spectra may know more than they have published. If you know of an earlier result, please open an issue.

Two more stars passed only in the second measurement and get no mass from us:

- **TOI-407.** ExoFOP already lists it as a star with a low-mass stellar companion, with a swing of 14.15 ± 0.31 km/s. We learned this after pushing the prediction. Gaia and TESS alone had given 14.3 (10.2 to 18.6), so this is a good check of the method.
- **TOI-2463.** An evolved, variable, fast-spinning star. The predicted swing is small and the spectra are hard to measure. We do not claim a companion.

## Predictions that failed

| Star | Predicted companion (Jupiters) | What the spectra show |
|---|---|---|
| TIC 142111219 | 27 | The velocity is constant to about 0.03 km/s in HARPS. There is no heavy companion at 13.87 days, so it is still a good planet candidate. |
| TOI-5295 | 31 | No swing. The spectra are faint. ExoFOP had already retired it as a blended eclipsing pair. |
| TOI-4768 | 24 | It moves about half as much as predicted, and not along the predicted curve. |
| TOI-4505 | 131 | Refuted in the first measurement, undecided in the second. A hot, pulsating star whose lines are too broad to measure well. |

We expected failures: 17 of the 18 stars were below the detection limit of the scan (34.1), and we said before the test that some signals might be false. The first three above had scores near 13. A low score does not always fail, though: TOI-6618 (14) and TOI-2219 (10) passed.

## TOI-6618: a likely brown dwarf

The companion weighs **38.8 ± 3.6 Jupiters**. That is far above a planet and far below the lightest star.

- **Two data sets agree without sharing anything.** The ESO spectra alone give 38.8 (35.3 to 42.3). Gaia alone gives 40 (27 to 54). The second measurer's ESO velocities alone give 38.2 (34.4 to 42.1).
- **The orbit fits well.** The 12 ESO velocities scatter by 0.09 km/s around it. The star swings by 2.16 ± 0.09 km/s.
- **Size.** The TESS dip has steep sides and a nearly flat bottom, and is seen cleanly on eight orbits, 35.789 days apart. We get 0.95 ± 0.05 Jupiter radii if the star has 1.90 solar radii, which is a normal size for a brown dwarf. A ninth dip looks too shallow because the data restart in the middle of it after a gap, so we left it out. We see no second dip deeper than about 200 parts per million.
- **Line shapes.** The asymmetry of the lines does not follow the velocity (correlation -0.11, p = 0.72). The line width shows a weak trend (+0.59, p = 0.04) that should be checked with better spectra.
- **Weak points.** The star's mass and radius come from a catalogue. A faint unresolved star could dilute the dip or the velocities. The candidate was first listed by Montalto et al. (2020), and teams that observed it in 2022 and 2023 may have a paper coming.

`check_6618.py` repeats the velocity checks and `dip_6618.py` the dip fit.

![The dip and the velocities of TOI-6618](../figures/toi6618.png)

## Cautions for the others

- For TOI-6852, Gaia's own DR4 orbit table gives a companion of at least 85 Jupiters (quoted by Stinga). We get 66.2 ± 5.2 and do not know why they differ. It may be a small star.
- Stars with 3 or 4 spectra have uncertain orbits. TOI-4246 also has lines of changing width, which can mean a blend.
- TOI-3490's dip suggests about 1.4 Jupiter radii. That is too large for an old object of 76 Jupiters, so the star's size, the dip or the mass may be off.
- TIC 53938271 and TOI-3490 are within their errors of the limit between brown dwarfs and stars.

## Files

| File | Content |
|---|---|
| `measured.csv`, `verdicts.csv` | first measurement of all 128 spectra and its score |
| `measured_blind_second.csv`, `verdicts_blind_second.csv` | second measurement and its score |
| `excluded.csv` | the four spectra left out of the masses |
| `masses.csv` | orbits and masses |
| `raw_*.csv`, `raw_*.npz` | line profiles from `measure.py`, so nothing has to be downloaded again |
| `broad_*.csv` | our own later attempt on the fast-spinning stars, not used in any score |

```
python3 batch2/combine.py                      # velocities from the stored line profiles
python3 batch2/check.py batch2/measured.csv    # score of the first measurement
python3 batch2/masses.py batch2/measured.csv 162620529,166671025,39017649,169448771,23435610,291465998,53938271,350432166,278138619,67566164,394223845,394492339   # masses of the 12 stars (10 s)
```

## Credits

Based on observations collected at the European Southern Observatory under ESO programmes 0100.A-9007(A), 0102.A-9006(A), 0103.A-9004(A), 0103.A-9008(A), 0104.A-9007(A), 0104.C-0588(A), 0106.A-9003(A), 0106.A-9004(A), 0107.A-9003(A), 0108.A-9003(A), 0108.A-9007(A), 0109.A-9003(A), 0109.A-9025(A), 0110.A-9011(A), 0110.A-9035(A), 0110.A-9036(A), 0111.A-9011(A), 0111.A-9019(A), 108.22A8.001, 108.22LR.001, 109.2374.001, 109.239V.001, 110.2460.001, 111.254T.001, 112.265K.001, 112.2666.001, 113.26XQ.001 and 113.26XR.001, obtained from the ESO Science Archive Facility.

The lists named above are by [Munim Technologies](https://github.com/munimtechnologies/gaia-orbit-transits), [Canli](https://github.com/arhancanli/quantavane-astronomy-records), [Stinga](https://doi.org/10.5281/zenodo.24857120), [transit-trials](https://github.com/derek/transit-trials), [Badul](https://doi.org/10.5281/zenodo.24969300) and [Semedo](https://doi.org/10.5281/zenodo.25358425). The first measurement was made with Claude (Anthropic) and the second with GPT (OpenAI). Neither replaces a human check.
