# Do published planets survive data their discoverers had not seen?

We took planets found by the wobble of their star and looked at each one again, using only HARPS velocities from **after** its discovery paper.

**175 planets around 129 stars could be tested. 105 gave a clear answer, and 102 of those are still there.** The other three had already been revised by other teams. So published planets hold up well, and this test turned up no new failure by itself. It did point us to [HD 38283 b](../hd38283/), which came out undecided here and failed a sharper test.

No professional astronomer has checked this.

| Verdict | Planets | Meaning |
|---|---|---|
| Persists | 102 | the signal is in the new data |
| Faded | 2 | the published signal is not there, although we could have seen it |
| Changed | 1 | something is there, but weaker than published |
| Undecided | 70 | the new data cannot tell |

For small signals, below 5 m/s: 26 persist, 1 faded and 29 are undecided.

## The three that did not pass

| Planet | Published swing (m/s) | In the new data (m/s) | Already known |
|---|---|---|---|
| 61 Vir d | 3.25 | 1.2 | questioned by [Rosenthal et al. 2021](https://arxiv.org/abs/2105.11583), found again at about 1.5 m/s by [Laliotis et al. 2023](https://arxiv.org/abs/2302.10310) |
| HD 47186 c | 6.65 | 0.4 | [Ruggieri et al. 2026](https://arxiv.org/abs/2607.09320) give it a much longer orbit |
| HD 16417 b | 5.0 | 3.1 | [Nielsen et al. 2020](https://arxiv.org/abs/2007.00497) gives 4.0 ± 0.3 m/s |

"Faded" does not mean that a planet does not exist. For the first two, a planet with a different orbit or a smaller swing fits.

## How it works

For each planet we fit the new velocities with the star's other planets, a trend and zero points, and measure the swing at the published period. We compare it with the same measurement at 2,000 other periods (is there a signal at all?) and with 2,000 copies of the published planet added at those periods (is it as strong as published?). [PROTOCOL.md](PROTOCOL.md) has the details.

## Controls, including what failed

| Control | Limit | Result |
|---|---|---|
| 200 periods with no planet must not "persist" | 2 | **9, failed**; after Amendment 1: 1 |
| 200 added planets must not "fade" | 2 | 1, then 0 |
| 12 strong planets must all persist | 12 | **10**; GJ 876 c and HD 27894 b were undecided |

We changed the protocol after the first control failed and before computing any real verdict ([AMENDMENT-1.md](AMENDMENT-1.md)). GJ 876 c pulls on its neighbours, so a fixed orbit does not describe it well.

A second AI model (GPT-6.3) wrote its own code for the same protocol: 96 persist, 2 faded, 1 changed and 78 undecided. It flagged the same three planets, and no verdict contradicts ours. Its no-planet control failed narrowly (3, limit 2). See [second-model/](second-model/).

## Two more screens

- **Test B** ([AMENDMENT-2.md](AMENDMENT-2.md)): planets found without HARPS, using every HARPS night. 80 tested: 49 persist, 30 undecided, 1 changed (HD 16417 b again).
- **Test C** ([AMENDMENT-3.md](AMENDMENT-3.md)): also uses the published timing of the orbit. Most of its alarms come from wrong or rounded dates in the catalogue, so **do not read `testC.csv` as a list of false planets**. It gave no further case.

## Limits

- 222 published planets have at least 10 later HARPS nights. The 175 are the ones with enough nights and a long enough stretch. They are bright, well-studied stars, so 102 of 105 is not a failure rate for planets in general.
- "After the paper" means after the month it appeared. Some teams may have taken part of the later data themselves.
- Test B and test C were added after we had seen the first verdicts.

## Files

| File | Content |
|---|---|
| `PROTOCOL.md`, `AMENDMENT-*.md`, `PROTOCOL.sha256` | the rules and their fingerprints |
| `verdicts_real_mlc.csv`, `verdicts_real_drs.csv` | main test with SERVAL and with ESO pipeline velocities (`-` means not testable, with the reason) |
| `verdicts_B_mlc.csv`, `testC.csv` | the two further screens |
| `control_*.csv` | controls (`_v1` is before Amendment 1) |
| `planets.csv`, `tper.csv` | the columns we used from NASA's table, downloaded on 1 January 2027 |
| `lib.py`, `run.py`, `testc.py` | the code |

To run it, unzip `HARPS_RVBank_ver02.csv` from [RVBank](https://github.com/3fon3fonov/HARPS_RVBank) into this folder, then `python3 run.py real mlc`, `python3 run.py null` and `python3 run.py inject`.

## Credits

Velocities: HARPS RVBank v2 ([Trifonov et al. 2020](https://arxiv.org/abs/2001.05942), [Perdelwitz et al. 2024](https://arxiv.org/abs/2311.12438)), from observations at the European Southern Observatory. Planets: the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu), which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.
