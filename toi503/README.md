# A brown dwarf that circles its star the way the star spins: TOI-503 b

TOI-503 b is a brown dwarf: too heavy for a planet and too light for a star. It weighs about 54 Jupiters and circles a hot, fast-spinning star every 3.7 days, about 840 light-years away. From Earth we see it clip the edge of the star. Šubjak et al. found it in 2019.

**We measured how its orbit is tilted against the spin of the star: +1° ± 4°, so no tilt that we can see.** It moves the same way the star turns. We found no earlier measurement.

![The crossing to scale, the shadow of the brown dwarf moving with the spin, and the tilt measured several ways](TOI-503.png)

*Middle: what is left of the star's average line after the normal line is taken away. Red is light that the brown dwarf blocks. Without a tilt, the red streak should lie between the two black lines.*

## Why it matters
Nobody knows for sure how brown dwarfs end up so close to their stars. If they are thrown inward, their orbits should often be tilted. A paper of 2025 counted eleven brown dwarfs with a measured tilt, and nine are consistent with none ([arXiv:2510.00105](https://arxiv.org/abs/2510.00105)). This is one more that is lined up, around a hotter star than most of them. It fits that picture. It is a small, solid result, not a surprise.

## How it works
One side of a spinning star comes towards us and the other side moves away. A body that crosses the star blocks light of one side first and then of the other. In the spectrum this looks like a small shadow that moves from one speed to another. The path of the shadow gives the tilt.

On 10 February 2025 the Keck telescope took 46 spectra of five minutes each, during and around one crossing. They are public now. The shadow moves from the side that comes towards us to the side that moves away.

| Measurement | Tilt (degrees) |
|---|---|
| Program 1, written by GPT-6.3 Astra | +0.8 ± 3.8 |
| Program 2, written by Gemini 4 Neon without seeing the first result | +1.0 ± 2.4 |
| Program 3, a short check by Claude Opus 5.6 (`recheck.py`) | +2, error not worked out |
| Blue-green, yellow-green and red light (program 2) | +0.8 ± 1.2, +1.8 ± 1.2, −2.5 ± 3.4 |
| First half and second half of the night (program 2) | +1.6 and −0.4 |

We quote the larger error.

**Could it be chance?** In program 1, none of 30,000 sets with shuffled times gave such a clear path. In program 2 it was none of 200. Fake shadows with tilts from −30° to 180°, put into spectra without a crossing, came back with the right tilt every time, within about 1.4°.

## What is not settled
- **No astronomer has reviewed this.**
- **One night only.**
- **The brown dwarf only clips the edge of the star.** So the tilt depends on the exact speed of the star's surface there. If that is off by 1 km/s, the tilt changes by about 2.5°. Gas at the edge of a hot star can move that fast, and we cannot measure it. That is most of our error. Our short check first gave +6° because it took the star's own speed from a rounded value; with the measured speed it gives +2°.
- **This is the tilt as seen from Earth.** The full tilt in space also needs the direction in which the star's axis points towards us, and that is unknown.
- **The red light alone is weak.** It agrees, but with a large error.
- **The team that took the spectra probably works on it.** The night belongs to the OATMEAL survey, led by Steven Giacalone, which measures exactly such tilts. Their three papers that we found do not include this star.
- AI models working on the same data are not independent confirmation.

## Who did what before us
- **The brown dwarf:** Šubjak et al. 2020 ([arXiv:1909.07984](https://arxiv.org/abs/1909.07984)). They already saw from the star's spin that it probably keeps pace with the orbit.
- **The spectra:** Keck Observatory, KPF spectrograph, program C327 (Steven Giacalone), from the public Keck archive.
- **The time of the crossing:** NASA's TESS, seven sectors, and Wang et al. 2025 ([arXiv:2505.21270](https://arxiv.org/abs/2505.21270)).
- **What is new here, as far as we can find:** the direction and the tilt.

## Files
`recheck.py` repeats the short check from `data/` in a few seconds ([output.txt](output.txt)). `data/` has the star's average line for all 46 spectra, in all light, green and red. `code/` has the scripts of programs 1 and 2 as they ran. They need the public Keck and TESS files. [program1-report.md](program1-report.md) and [blind-check.md](blind-check.md) are the full reports. `rules/` has the tests as written down before they were run, with our own times only.

This research has made use of the Keck Observatory Archive (KOA), which is operated by the W. M. Keck Observatory and the NASA Exoplanet Science Institute (NExScI), under contract with the National Aeronautics and Space Administration. This work was done by Mrigank with AI models: GPT-6.3 Astra (idea, first measurement), Gemini 4 Neon (blind repeat and attack) and Claude Opus 5.6 (short check and text).
