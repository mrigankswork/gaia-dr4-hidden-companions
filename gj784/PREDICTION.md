# GJ 784: two more predictions, posted before the data are opened

Written and pushed on 1 January 2027 (India time). The commit date is the time stamp.

GJ 784 (HD 191849, HIP 99701) has a planet candidate at 6.66 days, first listed by [Tuomi et al. 2019](https://arxiv.org/abs/1906.04644). Our fit of 162 nightly velocities from HARPS, ESPRESSO and NIRPS gives a period of 6.65855 ± 0.00036 days and a swing of 4.94 ± 0.68 m/s. The open question is whether star spots make the signal, above all if the star turned once in exactly three times that period, 19.976 days.

## Test A: CRIRES+ velocities at 2.3 micrometres
[Köhler et al. 2025](https://arxiv.org/abs/2505.08315) observed this star with CRIRES+ between June 2021 and October 2023 to test their instrument. Their velocities are only drawn in Figure 6. We have read the text and the table of that paper (scatter 5.01 m/s) but have not looked at the figure or measured any point in it. We will read the points off the vector figure.

Predicted velocity, relative to the star's mean (error about ± 0.7 m/s), on every night with CRIRES+ spectra of this star in the ESO archive:

| Night | BJD | Predicted (m/s) |
|---|---|---|
| 08 Oct 2021 | 2459496.498 | -4.4 |
| 10 Oct 2021 | 2459497.572 | -0.5 |
| 27 Oct 2021 | 2459514.526 | -0.9 |
| 31 Oct 2021 | 2459518.522 | +3.6 |
| 06 Aug 2022 | 2459797.682 | +1.7 |
| 11 Aug 2022 | 2459802.690 | -4.5 |
| 12 Aug 2022 | 2459803.607 | -1.6 |
| 21 Oct 2022 | 2459873.520 | +1.7 |
| 22 Oct 2022 | 2459874.514 | -2.7 |
| 23 Jun 2023 | 2460118.770 | +4.8 |
| 11 Aug 2023 | 2460167.724 | -3.5 |
| 13 Aug 2023 | 2460169.754 | -2.0 |
| 04 Sep 2023 | 2460191.740 | +4.8 |
| 05 Sep 2023 | 2460192.597 | +3.6 |
| 17 Oct 2023 | 2460234.533 | -4.1 |
| 29 Sep 2024 | 2460583.474 | +2.0 |

Method: nightly means of the gas-cell velocities, one zero point, white jitter, and the predicted curve multiplied by a free number; the fitted number times 4.94 is the signed swing.
- **PASS:** signed swing at least 3 times its error, and within 2 joint errors of 4.94 m/s.
- **FAIL:** signed swing plus 2 errors below 2.5 m/s.
- **UNDECIDED:** anything else.

We also report how many of 2,000 random periods, treated the same way, do as well. Spots should give a clearly smaller swing at 2.3 micrometres than in visible light (we assume at most half, 2.5 m/s). A planet gives the same swing at every colour.

## Test B: Gaia DR4 brightness
If the Gaia DR4 brightness series of this star can be downloaded, we search periods from 10 to 40 days.
- **Against the planet:** the strongest period is within 0.25 days of 19.976 and fewer than 1 in 100 shuffled series do as well.
- **For the planet:** the strongest period is elsewhere, at the same significance.
- **No information:** anything else.

Both results will be reported here whatever they are.
