# GJ 784: measuring the CRIRES+ spectra ourselves, rules posted first

Written and pushed on 2 January 2027 (India time), before any CRIRES+ spectrum of this star was downloaded. The commit date is the time stamp.

In the earlier test ([PREDICTION.md](PREDICTION.md), test A) we read the CRIRES+ velocities from the pixels of a figure. They gave a swing of 1.0 ± 1.4 m/s where the planet predicts 4.94 ± 0.68. Now we measure the velocities from the reduced spectra in the ESO archive, with our own code. The archive also has 11 nights from 2024 to 2026 that are not in the [2025 paper](https://arxiv.org/abs/2505.08315).

## How
- Data: every reduced CRIRES+ spectrum of the star in the K band near 2.2 micrometres. Spectra taken through the gas cell give the velocities. Spectra without the cell give the star's own line pattern.
- Model: star pattern × gas cell × Earth's air, blurred by the instrument, fitted piece by piece of spectrum with a free wavelength scale.
- **No peeking:** we tune the code only on how well two halves of the same night, and different pieces of the spectrum, agree. We do not compare any velocity with the predicted curve until the code is frozen and its checksum is written down.
- Nightly means, one zero point, free extra scatter, and the predicted curve multiplied by a free number, as before. The fitted number times 4.94 is the signed swing.

## Rules
**Test C, all nights.** The same rule as test A:
- **PASS:** signed swing at least 3 times its error, and within 2 joint errors of 4.94 m/s.
- **FAIL:** signed swing plus 2 errors below 2.5 m/s.
- **UNDECIDED:** anything else.

**Test D, only the nights that are not in the paper.** Same rule. We expect it to be too weak to decide alone, and we report it either way.

**Is the code good enough?** Before the curve is opened, we add the predicted planet to the velocities and check that the fit returns it. We also report the error of the swing. If it is above 1.65 m/s, a true planet could not reach 3 times its error, and we will say so.

We also report how many of 2,000 random periods do as well, and how our velocities compare with the published figure. The results will be added here whatever they are.

## Predicted velocities
Relative to the star's mean, error about ± 0.7 m/s.

| Night | BJD | Predicted (m/s) | In the 2025 paper |
|---|---|---|---|
| 08 Oct 2021 | 2459496.504 | -4.4 | yes |
| 09 Oct 2021 | 2459497.575 | -0.5 | yes |
| 26 Oct 2021 | 2459514.528 | -0.9 | yes |
| 30 Oct 2021 | 2459518.523 | +3.6 | yes |
| 07 Jun 2022 | 2459738.800 | +4.8 | yes |
| 27 Jun 2022 | 2459758.833 | +4.9 | yes |
| 05 Aug 2022 | 2459797.689 | +1.7 | yes |
| 10 Aug 2022 | 2459802.697 | -4.6 | yes |
| 11 Aug 2022 | 2459803.614 | -1.6 | yes |
| 12 Sep 2022 | 2459835.485 | -4.9 | yes |
| 17 Sep 2022 | 2459840.513 | +0.4 | yes |
| 28 Sep 2022 | 2459851.517 | +3.8 | yes |
| 01 Oct 2022 | 2459854.583 | -2.9 | yes |
| 08 Oct 2022 | 2459861.587 | -4.0 | yes |
| 18 Oct 2022 | 2459871.484 | +3.8 | yes |
| 20 Oct 2022 | 2459873.521 | +1.7 | yes |
| 21 Oct 2022 | 2459874.516 | -2.8 | yes |
| 27 May 2023 | 2460092.931 | +3.0 | yes |
| 22 Jun 2023 | 2460118.777 | +4.9 | yes |
| 10 Aug 2023 | 2460167.730 | -3.6 | yes |
| 12 Aug 2023 | 2460169.760 | -2.0 | yes |
| 18 Aug 2023 | 2460175.645 | -4.5 | yes |
| 03 Sep 2023 | 2460191.746 | +4.9 | yes |
| 04 Sep 2023 | 2460192.603 | +3.7 | yes |
| 13 Sep 2023 | 2460201.663 | -4.9 | yes |
| 16 Sep 2023 | 2460204.473 | +4.0 | yes |
| 01 Oct 2023 | 2460219.570 | +2.5 | yes |
| 15 Oct 2023 | 2460233.483 | -0.2 | yes |
| 16 Oct 2023 | 2460234.536 | -4.2 | yes |
| 07 Jun 2024 | 2460469.859 | +0.1 | no |
| 16 Jun 2024 | 2460478.831 | +4.0 | no |
| 12 Jul 2024 | 2460504.927 | +4.9 | no |
| 05 Aug 2024 | 2460528.537 | -4.5 | no |
| 30 Aug 2024 | 2460553.492 | -2.0 | no |
| 17 Sep 2024 | 2460571.476 | +4.9 | no |
| 29 Sep 2024 | 2460583.490 | +2.1 | no |
| 07 Oct 2024 | 2460591.496 | +4.9 | no |
| 12 Oct 2024 | 2460596.499 | +0.7 | no |
| 22 Oct 2024 | 2460606.506 | -0.8 | no |
| 30 Aug 2026 | 2461283.661 | +4.9 | no |

---

## Results (added 2 January 2027, after the rules above)

The code and the velocities were frozen and pushed in commit `285a930` before the curve was opened.

| | Nights | Swing along the predicted curve | Verdict |
|---|---|---|---|
| **Test C**, all nights | 39 | 3.40 ± 1.19 m/s, 2.9 times its error, 1.1 joint errors from 4.94 | **UNDECIDED** |
| **Test D**, nights not in the paper | 11 | 5.89 ± 3.06 m/s, 1.9 times its error | **UNDECIDED** |

- **Was the code good enough?** A fake planet came back at 100 %. The expected error was 1.28 m/s, below the limit of 1.65.
- **Random periods with free timing:** 42 of 2,000 do as well. Of 2,000 random curves, 6 give as large a swing in the predicted direction.
- **Against the published figure:** on the nights that both have, the figure gives 2.2 ± 1.6 m/s and our velocities 2.3 ± 1.2. The low value of test A came from nights that are not in the archive list we used.
- **A slip found later:** our correction for the Earth's motion left out a term of at most 2.5 m/s. Put right, test C gives 3.54 ± 1.25 and test D 5.86 ± 3.34. Both stay undecided.
- **Two differences from the plan:** the table above lists 40 nights, but one of them (3 September 2023) has no spectrum with the gas cell. We compared two halves of the spectrum and repeats within a night, not two halves of each night.
