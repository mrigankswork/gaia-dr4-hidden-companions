# A planet candidate that is far too heavy to be a planet

TIC 63940954 dims by 1% every 15.48 days. In 2026 it was published as a high-probability planet. The star's own motion shows that the object crossing it weighs **0.085 ± 0.003 Suns (89 ± 3 Jupiters)**. That is most likely a very small star, close to the lowest mass a star can have (about 0.075 to 0.080 Suns). There is a 6% chance that it is below 0.080 Suns, where a brown dwarf becomes possible.

We predicted the star's velocity on 14 nights from Gaia DR4 and TESS alone, wrote the predictions down, and only then downloaded public ESO spectra from those nights. All 14 measured velocities fell inside the predicted 68% range.

![Dips and velocities of TIC 63940954](figures/prediction_test.png)

This is a data release from 31 December 2026, extended on 1 and 2 January 2027. No professional astronomer has checked it yet.

## Giant planets in the Beehive cluster: two at JS 196, and a candidate at JS 142

The Beehive is a cluster of stars born together about 650 million years ago. As far as we know, only three giant planets had been found there from the speeds of their stars. In 349 stars of the public HARPS-N archive, two Beehive stars stand out. **JS 196 has two giant planets, on orbits of 42.0 and 113.8 days, of at least 0.69 ± 0.05 and 0.83 ± 0.06 Jupiters.** JS 142 has a candidate, at 76.3 days and at least 0.50 ± 0.06 Jupiters. Young stars have big spots that can fake a planet, so we made thousands of stars with spots only, turning as fast as Kepler saw the real ones turn: none of 4,722 came near JS 196, one of 5,023 reached JS 142. The signals are the same in all colours, with two ways to measure the speeds, and in a blind check by a second AI model. A third AI model tried to break the result: it agrees on JS 196 and calls JS 142 unsure. All speeds come from one telescope, and no astronomer has reviewed this. **About 25 nights between February and May 2027 should settle JS 196.** [beehive/](beehive/) has the speeds, code, rules and everything that is not settled.

![Three orbits with the speeds as measured, each planet measured five ways, and made-up stars with spots only](beehive/beehive.png)

## A planet suggested in 2019 shows up in a second telescope: GJ 3822 b

GJ 3822 is a red dwarf 66 light-years away. In 2019 Tuomi et al. suggested a planet there from 66 nights with one telescope, on an orbit of 514 to 778 days. Nobody had confirmed it. **We found the same signal in 153 public nights of HARPS-N that they did not use.** One orbit takes **632 (628 to 638) days**, and the planet weighs at least **64 ± 9 Earths**, between Neptune and Saturn. Gaia limits it to half a Jupiter. All colours show it equally, and none of 3,150 made-up stars with spots and no planet came as far. Two of our tests missed their mark, and the page says which. A different planet suggested at this star in 2022, with a 25-day orbit, is not seen. [gj3822/](gj3822/) has the speeds, code, rules and a blind check by a second AI model.

![GJ 3822: fifteen years of speeds with one orbit, both telescopes folded, and made-up stars without a planet](gj3822/GJ-3822.png)

## A brown dwarf that circles its star the way the star spins: TOI-503 b

TOI-503 b weighs about 54 Jupiters and circles a hot, fast-spinning star every 3.7 days. Public Keck spectra of one crossing show its shadow moving across the star with the spin. **Its orbit is tilted by +1° ± 4° against the star, so no tilt that we can see.** We found no earlier measurement. A second AI model repeated it without seeing the first result and got +1.0° ± 2.4°. It is one night only, and the observing team probably works on it. [toi503/](toi503/)

![The crossing to scale, the shadow of the brown dwarf moving with the spin, and the tilt measured several ways](toi503/TOI-503.png)

## A doubted giant planet, supported by public Keck spectra: TOI-1260

Three small planets cross this orange dwarf. In December 2026 the Gaia team listed a possible giant far outside them, but wrote that it could be spurious, because the star's known speeds showed no trend. **Speeds able to test it were already public.** Keck spectra from 2025 show the star's speed rising by **82 ± 20 m/s** in ten weeks. Six quiet stars changed by 27 m/s at most across the same months. One orbit fits Gaia, Keck and the older speeds: **2.9 (2.6 to 3.3) Jupiters, 4.2 years, clearly oval**. A blind repeat by a second AI model agrees. This is support, not proof: there are only three nights, the spectrograph was serviced between them, and our first rule for success was not met. **In spring 2027 the star should be about 125 m/s slower**, so it can be checked now. [toi1260/](toi1260/)

![TOI-1260: the jump in every colour, the quiet stars next to it, Gaia's forecast, and the joint orbit](toi1260/TOI-1260.png)

## A hidden companion of 13 Jupiters, shown three ways: TOI-4103

A giant planet crosses this Sun-like star every 12 days on an oval orbit. Gaia's new data list a possible second orbit of 3.5 years. We show that it is there: **the star's speed, the star's position and the timing of the crossings all agree on it.** The outer companion weighs **12.8 (12.0 to 13.7) Jupiters**, the inner planet **2.44 ± 0.13**, and their orbits are truly tilted by about 21°, which is rarely known. We wrote down how the crossings of 2019 and 2020 should shift before we measured them, and the prediction passed. Crossing times measured by an outside survey follow the same orbit. A blind repeat by a second AI model gives the same system. The next clear shift comes in **November 2027**. [toi4103/](toi4103/)

![TOI-4103: speeds of the star for both bodies, the shifted crossings, and the weight from each kind of data](toi4103/TOI-4103.png)

## Six giant planets weighed with public NEID speeds

We went through the whole public archive of the NEID spectrograph and weighed six TESS candidates whose weight is in no paper or catalog we know of (the TRES team had posted rough estimates for four). All are giant planets, from **0.38 Jupiters** (TOI-6175 b, lighter than water) to **5.9 Jupiters** (TOI-5241 b, on an oval 4.8-day orbit). Two more, TOI-3830 b and TOI-3812 b, are likely, with one check open. A blind repeat by a second AI model agrees on every swing. The same code first weighed 71 known planets; of the 21 with a clear signal, 19 agree with the published value. [neid-giants/](neid-giants/)

![Speeds of eight stars along the orbit, and the test on planets that others had weighed](neid-giants/neid-giants.png)

## The hidden orbit of a giant planet, found: TOI-941 c

TESS saw something large cross the star TOI-941 only twice, seven years apart. That left 44 possible orbits. Public speeds from the HARPS telescope pick one: **50.584 days**. From the speeds alone we could tell when the planet should have crossed the star, and it matches both dates. The system has **a giant of 0.72 ± 0.04 Jupiters and an inner planet of 31 ± 4 Earths**, and we found no earlier weight for either planet. The next crossing is on **5 February 2027**, so anyone with a small telescope can test this. [toi941/](toi941/)

![TOI-941: speeds of the star for both planets, the choice of period, and both crossings seen by TESS](toi941/TOI-941.png)

## Four giant planets weighed: TOI-6409 b, TOI-6596 b, TOI-6440 b and TOI-4262 b

TESS had listed these four as planet candidates, known by size but not by weight. We measured public HARPS spectra of the four stars. All of them move back and forth in step with the dips, and the weights are **1.35, 0.39, 0.99 and 0.78 Jupiters**. We found no earlier weight for the first three. Correction: TOI-4262 b was weighed before us by the public list orbitlight, which gives 0.35 Jupiters; the folder explains the difference. Orbits fitted to the older nights predicted eight of nine nights that we had overlooked for TOI-6440, TOI-6409 and TOI-347, a planet that others weighed first. TOI-6409 b is one of the widest planets known, with a 37-hour year. TOI-6596 b is a light giant on a 26-day orbit around a fairly bright star. TOI-4262 b rests on eight nights only. [giants-weighed/](giants-weighed/) has all the speeds and limits, two weights that Edward Roske published first and we can confirm, and two candidates that failed our checks.

![Speeds of four stars along the orbit, and the four planets among those already weighed](giants-weighed/giants.png)

## Is it a planet? Putting HD 103559 b to the test

On 30 November 2026 Aayush Kadam published a 3.7-day signal at the star HD 103559, 144 light-years away, and left open whether a planet causes it. We tried to explain it in other ways: star spots, a hidden second star, a heavy object seen from above. **Each explanation that we could test fails or is very unlikely.** The evidence strongly favours a hot giant planet of at least **0.45 ± 0.02 Jupiters**. It is not confirmed, because all the speeds come from one telescope. [hd103559/](hd103559/) has the tests, including the one that our own rule left undecided.

![Four tests of HD 103559 b](hd103559/tests.png)

## A planet candidate with a date to prove it: HD 146817 b

Shawn Pereira listed this candidate on 27 December 2026. From old CORALIE speeds we predicted what the HARPS telescope should have seen in 2022 and 2023, before opening those speeds, and **the prediction held**. Speeds and Gaia positions together give 2.4 (2.0 to 3.1) Jupiters on a very oval 7.2-year orbit. The star's speed should drop steeply in early 2027, so anyone with a good spectrograph can prove this orbit right or wrong this year. [hd146817/](hd146817/)

![HD 146817: speeds from two telescopes and the orbit, with the drop expected in 2027](hd146817/velocities.png)

## A giant planet on a 14.7-year orbit: HD 823 b

HD 823 is a Sun-like star 156 light-years away. 126 nights of CORALIE speeds from 2001 to 2024, made public in November 2026, show one orbit of **14.7 years**. Together with Gaia and Hipparcos positions they give a planet of **2.1 ± 0.2 Jupiters**. We wrote down what the HARPS spectrograph should see before we fitted its data, and it passed. Two other AI models then tried to break the result. It held, and the attempt showed that the star has its own activity cycle of about 7.2 years, which does not explain the planet.

Exopost had flagged the companion from a catalogue fit, and the Geneva team that took the spectra probably knows it. We found no published orbit. [hd823-hd24045-hd136257/](hd823-hd24045-hd136257/) has the data, the tests it missed, and weaker candidates at two more stars.

![HD 823: one planet orbit in 14.7 years above, the star's own 7.2-year activity cycle below](hd823-hd24045-hd136257/activity-cycle.png)

**Three known planets may have a heavier, distant sibling.** Old speeds of HD 44219, HD 216770 and HD 128356 curve as if a planet of 3 to 5 Jupiters circles far out. All three are candidates, had been flagged by others, and missed at least one part of our rule. [outer-giants/](outer-giants/)

## Second test: 18 more stars, predictions posted first

On 1 January 2027 we repeated the test on every star that met fixed criteria. We pushed the predictions to this repository and only then downloaded the spectra. By the rules we had posted, **10 predictions were confirmed, 7 were refuted and 1 could not be tested**. A second AI model measured the same 128 spectra without seeing a prediction and got 14 confirmed, 3 refuted and 1 undecided. [batch2/RESULTS.md](batch2/RESULTS.md) has every star, the failures and the reasons the two scores differ.

The most interesting star is **TOI-6618**, a TESS planet candidate with a 35.8 day period. Its companion weighs **38.8 ± 3.6 Jupiters**, so it is most likely a brown dwarf: too heavy for a planet and too light for a star. The ESO spectra alone and Gaia alone give the same mass. In December 2026 Munim Technologies had listed an unverified Gaia-only fit of 46 ± 12 Jupiters, and Semedo an upper limit of 78. The ground velocities confirm it and narrow the mass.

![Predictions and measurements for 16 of the 18 stars](figures/batch2_test.png)

## A planet listed since 2011 that HARPS does not see: HD 38283 b

HD 38283 b has been listed since 2011 as a giant planet on a one-year orbit that swings its star by 10 m/s. In 25 public HARPS nights the swing at that orbit is **0.6 ± 0.9 m/s**. The original signal follows the Earth's own motion, which points to a yearly error in the older velocities, although the discovery team looked for one and found none. We say "not seen", not "does not exist". [hd38283/](hd38283/) has the test and the arguments against it.

![What the published planet predicts for HARPS, and what HARPS saw](figures/hd38283.png)

It came out of a wider test. We took **175 published planets** and looked for each one in HARPS data taken after its discovery. Of the 105 with a clear answer, **102 are still there**, and the other three had already been revised by other teams. [audit/](audit/) has every verdict, and the control that failed first.

## A planet candidate 20 light years away, put through new tests: GJ 784 b

In 2019 a team listed a possible planet with a 6.66-day orbit around the red dwarf GJ 784. We tested it with rules written first. **It passed two tests and failed none; two questions are undecided.** The star moved on time in 31 unused ESPRESSO nights. Gaia DR4 shows that the star spins in 21.15 days, not the 19.98 days that the simplest star-spot explanation needs. We also measured 39 nights of infrared CRIRES+ spectra ourselves, 11 of them in no paper that we know of. They show a swing of 3.4 ± 1.2 m/s on time, just short of what our posted rule asks for. If it is a planet, it weighs at least 10.3 ± 1.4 Earths. It is a well supported candidate, **not proven**.

[gj784/](gj784/) has the data, the odds and the limits. It also has the same kind of check for 56 other candidates from that study: 11 of the 57 signals do not show up in newer data.

![Velocity of GJ 784 over one orbit, and the swing in each data set](figures/gj784.png)

## Two planets weighed from public spectra: HD 22946

HD 22946 (TOI-411) is a bright, Sun-like star with three known planets. Only upper limits on their weights had been published, as far as we can find. Public ESPRESSO spectra from 104 nights give **6.6 ± 1.0 Earths for planet c and 13.1 ± 1.7 for planet d**, and a hint of 3.4 ± 0.8 for planet b. A second AI model got the same answer without seeing ours. [hd22946/](hd22946/) has the data, the fit and the limits.

![How hard each planet of HD 22946 pulls on its star](figures/hd22946.png)

## Two planets with the same mass, built differently: HD 108236

HD 108236 is a bright, Sun-like star with five known planets. Public velocities from three telescopes give its two inner planets the same mass, **4.7 ± 0.4 and 4.8 ± 0.6 Earths**. One is as dense as rock. The other is a third wider, so it must hold a hydrogen layer or a lot of water. Rough masses had been published before; these are the first above 5 sigma that we could find. One of our five rules was badly designed and failed, and [hd108236/](hd108236/) explains it.

![Velocities and sizes of HD 108236 b and c](figures/hd108236.png)

## A "warm Jupiter" with the wrong period: TIC 250367029

TIC 250367029 is on the TESS list as a warm Jupiter with a 22.31 day period. Public HARPS spectra show that the period is **27.2682 days** and that the companion weighs **0.085 ± 0.005 Suns (88 ± 5 Jupiters)**: a star near the lowest possible mass, or just possibly a brown dwarf. The velocities alone told us when the dips should fall, and TESS shows them there in 2019, 2021, 2023 and 2026. This came out of a third test with predictions posted first. All three predictions failed, and [test3/RESULTS.md](test3/RESULTS.md) reports that too.

![Orbit and dips of TIC 250367029](figures/tic250367029.png)

## Five planet candidates weighed

Public HARPS spectra give masses for five TESS candidates that had none, as far as we can find: **TOI-1943.01 (15.5 Earths), TOI-2673.01 (14.5), TOI-2357.01 (58), TOI-2526.01 (87) and TOI-3185.01 (300)**. TOI-2673 also shows a second signal at 10.86 days, most likely another planet of at least 24 Earths. As a control we ran the same code on eight signals with published masses: six agree, and the two weakest (below 3 m/s) failed our detection rule and came out too large. [weighed/](weighed/) has the data, the checks and the limits.

![Velocity of each star, folded on the orbit](figures/weighed.png)

## A planet weighed: TOI-1036 b

TOI-1036 b was a validated planet without a published mass. Public HARPS velocities give **28.6 ± 2.7 Earths**, and a density a little below Saturn's. [toi-1036b/](toi-1036b/) has the data, the fit and the checks.

**Corrected on 1 January 2027:** three planets are wider than we first said: TOI-1036 b (6.3 Earths, was 6.0), TOI-2357.01 (12.9, was 11.95) and TOI-3185.01 (17.6, was 15.4). Avi Agola found this, and our own fits agree. The masses did not change. [size-check/](size-check/) explains each one.

## Results for the first three stars

| | TIC 63940954 | TIC 165795955 | TIC 199735531 |
|---|---|---|---|
| Period (days) | 15.478645 ± 0.000017 | 79.3434 ± 0.0011 | 31.308685 ± 0.000044 |
| Companion mass (Suns) | **0.085 ± 0.003** | **0.091 ± 0.008** | **0.119 ± 0.007** |
| Companion mass (Jupiters) | 89 ± 3 | 95 ± 8 | 125 ± 7 |
| Companion radius (Suns) | 0.106 ± 0.004 | 0.111 ± 0.005 | uncertain (grazing) |
| Eccentricity | 0.280 ± 0.008 | 0.47 ± 0.02 | 0.55 ± 0.03 |
| Star's velocity swing K (km/s) | 6.85 ± 0.06 | 4.86 ± 0.37 | 8.59 ± 0.50 |
| Chance it is below 0.080 Suns | 6% | 9% | under 0.1% |
| Ground velocities | 14 nights (ESO) | 8 visits (APOGEE), 1 night (LAMOST) | 6 nights (ESO) |
| Predicted before looking? | yes: 14 of 14 in the 68% range | no | yes: 1 of 6 in the 68% range, 6 of 6 in the 95% range |

A 13 Jupiter-mass object, the usual upper limit for a planet, would swing TIC 63940954 by about 1 km/s. We measure 6.85 km/s.

![All three stars](figures/three_companions.png)

## What is new, and what is not

- **TIC 63940954.** New: the orbit, the mass, and that it is not a planet. Not new: the dips. [Salinas et al. (2025)](https://arxiv.org/abs/2502.07542) and [Lafarga et al. (2026, RAVEN)](https://arxiv.org/abs/2603.22597) listed it as a planet candidate. Professional teams took these spectra in 2016 (as HATS545-003) and 2021 and may well know the answer. We found no published result.
- **TIC 165795955.** [Arhan Canli](https://github.com/arhancanli/quantavane-astronomy-records) listed it on 23 December 2026 as a possible star or brown dwarf, 0.057 to 0.141 Suns. We found it separately. New here: ground velocities confirm the orbit and fix the mass to 9%.
- **TIC 199735531.** [David Jütte](https://doi.org/10.5281/zenodo.25717366) listed it on 30 December 2026 as probable eclipsing stars with a 31.3086 day period, correcting the published 31.256 days. We found it separately. New here: the eccentric orbit and the mass.

We searched arXiv, Zenodo, GitHub, Skydex, VSX, SIMBAD, ExoFOP with its observing notes, and the lists by others named under Credits. SIMBAD has no entry for TIC 63940954 or TIC 199735531, and lists TIC 165795955 as a plain star. VizieR did not answer that day, and Zenodo would not serve two lists ([Stasiulis](https://doi.org/10.5281/zenodo.25652003) and [Rybkin](https://doi.org/10.5281/zenodo.25733863)). An older mention in any of these is possible. If you know of one, please open an issue.

## How it was found

1. We took dip signals from public TESS candidate lists and downloaded Gaia DR4 velocities, visit by visit, for their stars.
2. For each signal we held the period and dip time fixed and asked whether the velocities follow an orbit that crosses in front of the star at that moment. Eccentric orbits were allowed.
3. We repeated the fit at four wrong periods per signal, 30,552 fits in all, to see how often chance does as well. The threshold was set at 1 in 1,000.

The scan tested 7,638 signals on 7,020 stars and detected orbits on 108 stars. Twenty of them are known objects that it recovered without being told, such as TOI-2119 b and WASP-30 b. TIC 63940954 is the only companion below 0.1 Suns that we found in nobody else's list and that passed every later check.

## How small a companion the scan can see

We added 6,000 made-up orbits to real Gaia velocities and ran them through the same scan. The rules for this test were written before it ran (see [RULES.md](RULES.md)).

![Share of made-up companions found, by mass and brightness](figures/sensitivity.png)

| Star brightness (Gaia G) | 13 to 25 Jupiters | 40 to 60 | 80 to 100 | 140 to 200 |
|---|---|---|---|---|
| Brighter than 12 | 32% | 66% | 73% | 71% |
| 12 to 13 | 5% | 38% | 54% | 76% |
| Fainter than 13 | 0% | 15% | 26% | 50% |

- **False alarms:** 1 in 6,000 of the same stars passed with nothing added.
- **Masses:** for the orbits it finds, the fitted mass is typically within 10% of the true one.
- **Why it levels off near 70%:** about a quarter of the stars have velocities that scatter more than their stated errors, and our rules reject those.
- **What a non-detection means:** the 7,530 signals without a detection are only a limit at the rates above. They do not show that a companion is absent.

## Limits

- The masses assume one normal star that hosts the dips. For TIC 63940954 the TESS images are consistent with the target, its brightest neighbour is far too faint to cause the dip, and we see no compelling sign that the ESO line shapes follow the velocity. A faint unresolved third star is still possible. It is the main way this result could be wrong.
- The ESO spectra alone do not single out the 15.48 day period: 15.62 days fits about as well. Dips, Gaia and ESO together do.
- The mass error comes mostly from the mass of the bright star, taken from Gaia (1.07 ± 0.055 Suns). For the companion to be at 0.075 Suns the bright star would have to be 0.89 Suns.
- For TIC 199735531 the ESO spectra are faint, only two TESS images fall inside a dip, and a red neighbour lies 44″ away. Gaia alone gives 0.096 ± 0.013 Suns and both together give 0.119 ± 0.007.
- For TIC 165795955 no ground velocity falls near closest approach, where the star moves fastest, and the dip shape and the Gaia-only orbit disagree mildly about the star's density. One spectrum near closest approach would be the best next test.

## Check it yourself

```
pip install numpy scipy astropy matplotlib
python3 code/check_eso.py      # predictions against ESO spectra, final masses (10 s)
python3 code/check_ground.py   # the same for TIC 165795955 with APOGEE and LAMOST (2 s)
python3 code/check_three.py    # what Gaia alone says, with shuffle tests (5 s)
python3 code/predict_eso.py /tmp/p.csv && shasum -a 256 /tmp/p.csv   # remake the predictions
python3 code/measure_eso.py    # download the 20 spectra (60 MB) and measure them again (2 min)
python3 code/figure.py         # all figures
```

The Gaia-only masses differ a little between `check_three.py` and `check_eso.py` (0.085 and 0.088 Suns for TIC 63940954). The first averages over all orbits on a grid and the second fits the single best orbit. Both agree within their errors, and the adopted masses come from `check_eso.py` and `check_ground.py`.

`code/fetch_velocities.py` and `code/scan.py` repeat the scan, and `code/inject.py` repeats the test with made-up orbits (30 s). [RULES.md](RULES.md) has the rules written before each test, and our mistakes. The second test has its own [rules](batch2/RULES.md), code and tables in `batch2/`.

A second AI model measured the same spectra and light curves without seeing our numbers. From the ESO spectra it got 0.086 ± 0.003 and 0.122 ± 0.006 Suns. Its reports are in [independent-check/](independent-check/).

## Tables

| File | Content |
|---|---|
| `tables/three_companions.csv` | all numbers for the three stars |
| `tables/scan_results.csv` | every signal tested, with its score, its wrong-period score and other lists that name the star |
| `tables/injections.csv` | the 6,000 made-up orbits, what was added and what was found |
| `tables/stellar_companions_187.csv` | 187 planet candidates whose period matches a Gaia orbit with a star-sized companion; other lists name 143 of them |
| `tables/no_stellar_companion_878_signals.csv` | 878 signals on 859 stars where Gaia shows no sign of a star-sized companion on a circular orbit |
| `tables/eclipsing_stars_27_checked.csv` | TESS image checks of 27 of the 187; 19 dips confirmed on the target |

Read these with care:

- `also_listed_by` means the star appears in that list. It does not say who was first.
- The 187 are matches by period. In 17 of them the dips do not fall at either crossing time, and 23 carry a quality flag. Both are marked in the table.
- The 878 passed a screening test that assumes a circular orbit. An eccentric or blended companion could still hide there.

## Credits

Work by Mrigank ([@mrigankswork](https://github.com/mrigankswork)), done with AI models from Anthropic (Claude) and OpenAI (GPT).

- Based on observations collected at the European Southern Observatory under ESO programmes 098.A-9019(A), 098.A-9006(A), 098.C-0292(A), 0105.A-9001(A), 0107.A-9003(A), 0108.A-9003(A) and 114.27TE.001, obtained from the [ESO Science Archive Facility](https://archive.eso.org). The programmes used later are listed in [batch2/RESULTS.md](batch2/RESULTS.md), [test3/RESULTS.md](test3/RESULTS.md) and [weighed/](weighed/).
- This work uses data from the ESA mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC), and from the NASA mission [TESS](https://archive.stsci.edu/tess/), obtained from MAST.
- Velocities for TIC 165795955 come from [SDSS/APOGEE](https://www.sdss.org) and [LAMOST](https://www.lamost.org). Candidate pages come from [ExoFOP](https://exofop.ipac.caltech.edu/tess/).
- The line mask `code/G2.mas` is from the [CERES pipeline](https://github.com/rabrahm/ceres) (Brahm et al. 2017, MIT licence).
- Lists by others that we checked: [Binnenfeld et al.](https://arxiv.org/abs/2612.27380), [Stinga](https://doi.org/10.5281/zenodo.24857120), [Mukhanov](https://doi.org/10.5281/zenodo.24874719), [Badul](https://doi.org/10.5281/zenodo.24969300), [Daniel](https://doi.org/10.5281/zenodo.25209740), [van Dam](https://doi.org/10.5281/zenodo.25300369), [Kapsoulis](https://doi.org/10.5281/zenodo.25305275), [Semedo](https://doi.org/10.5281/zenodo.25358425), [MVFA](https://doi.org/10.5281/zenodo.25390997), [Reckling](https://doi.org/10.5281/zenodo.25622737), [Gilmore](https://doi.org/10.5281/zenodo.25683835), [Jütte](https://doi.org/10.5281/zenodo.25717366), [Canli](https://github.com/arhancanli/quantavane-astronomy-records), [Munim Technologies](https://github.com/munimtechnologies/gaia-orbit-transits), [Eclipses by Appointment](https://github.com/Snowstar38/eclipses-by-appointment), [transit-trials](https://github.com/derek/transit-trials), [Skydex](https://skydex.org). The tables name the list on every row that matches.

Code: MIT. Our text, figures and results: CC BY 4.0. Data from others keep their own terms (see `LICENSE`).
