*Report by GPT-6.3 Astra, as it wrote it. We only shortened local file paths. The scripts expect our folder layout; helper shell scripts and downloaded papers are left out.*

# Later HARPS data flag three published orbits. All three had already been revised.

Independent, unreviewed audit, 1 January 2027. **No new case survives follow-up.** The strongest finding is about which orbit the archive designates as default. For two of the three flagged planets a later published solution passes the same test. The third revised orbit is longer than the holdout. The protocol's first and default solutions are identical for all three, so agreement between those tests is automatic.

## Sample and checks

Of 222 planets around 159 stars, 177 around 129 stars met the initial eligibility criteria. Of these, 96 PERSISTS, 2 FADED, 1 CHANGED, 78 UNDECIDED. Three undecided cases had no admissible trial interval (HD 10180 h, HD 7449 b, HD 181433 d), leaving 174 with numerical comparisons. Another 45 were untestable. These counts describe a selected sample and cannot estimate a planet reliability rate.

|Control|Original|Amendment 1|
|---|---|---|
|Eligible K >50 m/s, P <100 d must all persist|12/12 pass|11/12 FAIL|
|200 absent, ≤2 persist|10/200 FAIL|3/200 FAIL|
|200 injected, ≤2 fade|0/200 pass|0/200 pass|

The original control also produced 15 CHANGED negatives and the amended one 8. The amended false persistences were HD 40307 b, HD 113538 c and HD 100655 b **at fake periods**. The fake tests used a single solution per draw. The injected control only tests false fading, not detection completeness. HD 149143 b had 11 nights and was ineligible. GJ 876 c is the amended positive failure. The match is GJ876 with 240 nights. A = 87.34 and 79.87 m/s versus K = 81 and 88.34. p0 = 0.002 and 0.0035, jitter 47.75 and 52.49 m/s. A diagnostic finer scan peaks near 30.23 d rather than 30.12 or 30.0881 d. [Resonant interactions](https://arxiv.org/abs/astro-ph/0503579) make fixed sinusoids unreliable here. The control still fails.

Original results were already computed here when the amendment arrived. I kept them in original/, verified both protocol hashes, then reran controls with new seeds before amended verdicts. Original counts were 104 persistent, 2 faded, 2 changed, 69 undecided and 45 untestable. The amendment moved 19 persistent to undecided, 11 undecided to persistent, 61 Vir d from changed to faded and BD-13 2130 b from faded to undecided. No additional threshold changes. The revised p0 ranks the maximum chi-square improvement on unchanged data, and the power gate requires median injected amplitude above the 95th noise percentile.

## The three amended flags

A is a fitted fundamental amplitude with a formal central-frequency error, not an eccentric Keplerian K. All amplitudes below are m/s. A zero probability means zero of 2,000 trials. The same spectra underlie both reductions.

|Planet|New nights / days spanned|Published K|New A|p0 / p1|Pipeline A|Earlier HARPS A|
|---|---:|---:|---:|---:|---:|---:|
|61 Vir d|134 / 4201|3.25 ± 0.39|1.21 ± 0.17|0.0175 / 0|1.04 ± 0.19|1.95 ± 0.24|
|HD 16417 b|102 / 2996|5.00 ± 0.40|3.06 ± 0.35|0 / 0.001|2.93 ± 0.36|4.31 ± 0.84|
|HD 47186 c|80 / 3084|6.65 ± 1.43|0.45 ± 0.22|0.7045 / 0|0.48 ± 0.22|6.99 ± 0.48|

**61 Vir d — already disputed and recovered at lower amplitude.** FADED also in DRS (0.0165 / 0), earlier 100 nights undecided. Omitting annual bins produced 10 faded, one changed, one undecided. The 123.01 d signal is close to one-third year. [California Legacy Appendix G](https://arxiv.org/pdf/2105.11583) raised a yearly systematic concern. [Laliotis et al.](https://arxiv.org/pdf/2302.10310) measured 1.47 ± 0.17 and [Harada et al. Appendix B.12](https://arxiv.org/pdf/2409.10679) recovered the planet. The supplied nondefault 123.15 d, K = 1.52 solution gives A = 1.18 ± 0.17, p0 = 0, p1 = 0.0695, PERSISTS. In particular the amended label does not mean the signal is absent. Rotation near 33.9 d is remote. Ten ESPRESSO visits yielded velocities but fall below 12 nights. [NASA](https://exoplanetarchive.ipac.caltech.edu/overview/61%20Vir) and [exoplanet.eu](https://exoplanet.eu/catalog/61_vir_d--627/) list it.

**HD 16417 b (λ² For b) — already revised.** CHANGED also in DRS (0 / 0.0005). Earlier 28 nights persisted. Four annual omissions changed and five persisted. A single additional low injection would move the primary p1 past threshold. [Nielsen et al., Table of orbital parameters](https://pure-oai.bham.ac.uk/ws/portalfiles/portal/103848495/aa37461_20.pdf) already obtained 17.251 d, e = 0.35 and K = 4.0 ± 0.3. Using those values with unspecified omega set to zero gives A = 3.21 ± 0.32, p0 = 0 and p1 = 0.2515, PERSISTS. Their probable 33 d rotation has a 16.5 d harmonic near the 16.46 d yearly alias. [NASA](https://exoplanetarchive.ipac.caltech.edu/overview/HD%2016417) and [exoplanet.eu](https://www.exoplanet.eu/catalog/lam2_for_ab--540/) list it.

**HD 47186 c — published 1,353.6 d orbit not seen in new data, already superseded.** DRS also faded (1 / 0). Earlier 67 nights showed a large amplitude but failed the sampling gate. All nine annual omissions faded. Old chromatic index has nominal p = 0.000020 at that period. No reliable rotation period was established here. The yearly aliases are 287.64 and 500.23 d. [GAPS LXXVII, Appendix A, Fig. A.21](https://arxiv.org/pdf/2607.09320) already found a much longer orbit, 5,838 +118/−215 d, e = 0.47 ± 0.02 and K = 8.4 ± 0.1 with HARPS and HIRES. A trend and offsets can absorb its partial arc. The revised orbit fails the span cut. [NASA](https://exoplanetarchive.ipac.caltech.edu/overview/HD%2047186) and [exoplanet.eu](https://exoplanet.eu/catalog/hd_47186_c--484/) list the companion.

**Original-only BD-13 2130 b (NGC 2423 3 b) — previously disputed.** Failed power. A single SERVAL value of −25,079 m/s inflates jitter to 4,006 m/s. Original DRS was undecided (181 ± 50), old baseline 559 d insufficient, only 2/8 annual omissions faded. [Delgado Mena et al.](https://arxiv.org/pdf/1807.09608) report bisector correlations and possible stellar variability. A 417 d photometric timescale is uncertain and the 714 d signal has a 747 d yearly alias. [NASA](https://exoplanetarchive.ipac.caltech.edu/overview/BD-13%202130) and [exoplanet.eu](https://www.exoplanet.eu/catalog/ngc_2423_3_b--407/) retain entries. No formal withdrawal identified for any of the four. All four have controversy flag 0 in the supplied snapshot. No previously unquestioned disappearance.

## Scope and limitations

The first/default split is in verdicts.csv. HD 82943 c, HD 46375 b and HD 160691 e had one changed and one persistent solution. HD 216770 b had one faded and one undecided. Follow-up selection used aggregate flags. For each aggregate flag checks.csv and seasons.csv report the pipeline, pre-cut and leave-one-365.25-day-bin fits. Annual bins start at the first night and reuse nuisance columns, so they approximate observing seasons. activity.csv uses nightly medians with block means and a trend removed. The smallest new nominal p across six indicators was 0.0149 (61 Vir Hα), 0.0499 (HD 16417 width), 0.0221 (HD 47186 chromatic index). These exploratory p values ignore red noise and multiple testing. Daily and yearly alias periods and windows are in aliases.log. The ESO live query returned 403. The local ESPRESSO inventory within 60 arcsec gave zero matches except 61 Vir. The ten velocities are in erv.csv. No independent ESPRESSO verdict.

The date cut cannot ensure no overlap with unpublished observations or subsequent fits. Newer solutions are diagnostic and can use these same data. All matches are in names. Eleven multi-name cones used the best-sampled noncompanion alias as recorded in NOTES.md. No merging. The amplitude scan uses nine points, fixed central jitter, a phase-averaged sampling error and raw Monte Carlo proportions. Wide windows can be undersampled. The 1% negative threshold failed even after the amendment, so treat labels as screening results. No reliable occurrence inference.

## Related work

Closest in intent is [CARMENES on seven known systems](https://arxiv.org/pdf/1710.01595), which brought new independent observations to published orbits. Closest in scale and recovery checks are [California Legacy](https://arxiv.org/pdf/2105.11583), [Laliotis](https://arxiv.org/pdf/2302.10310) and [SPORES-HWO II](https://arxiv.org/pdf/2409.10679). These surveys search or combine long archival baselines. [Trifonov](https://arxiv.org/pdf/2001.05942) and [Perdelwitz](https://arxiv.org/pdf/2311.12438) provide corrected RVs and activity data. I found no exact match to the month-cut, dual-solution HARPS design in this search. This does not establish priority.

## Reproduction

From audit-astra with the supplied snapshots, run the following. The amended code is already generated. amend.py regenerates it from original/audit.py. The controls take about a minute on this machine.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
P=python3
(cd ../audit && shasum -a 256 -c PROTOCOL.sha256)
$P prep.py > names
$P -W ignore audit.py control
$P -W ignore audit.py run
$P -W ignore follow.py
$P -W ignore stats.py > stats.txt
$P -W ignore compare.py
$P -W ignore revisions.py
$P -W ignore aliases.py
$P -W ignore diagnose.py
```

## Full breakdown

By default K in m/s, publication year, and approximate temperate status (0.25–2 Earth flux using archive insolation or stellar radius, temperature, mass and period). Missing values remain separate. This flux cut does not establish habitability.

```
verdict  CHANGED  FADED  PERSISTS  UNDECIDED  UNTESTABLE
row_0                                                   
<5             0      1        26         30           5
>=5            1      1        70         43          35
unknown        0      0         0          5           5
verdict  CHANGED  FADED  PERSISTS  UNDECIDED  UNTESTABLE
pub                                                     
1995           0      0         1          0           0
1998           0      0         1          0           0
1999           0      0         2          0           0
2000           0      0         8          3           0
2001           0      0         2          2           1
2002           0      0         4          6           0
2003           0      0         5          1           1
2004           0      0         9          5           1
2005           0      0         8          5           1
2006           0      0         6          4           3
2007           0      0         5          5           2
2008           0      0         2          0           1
2009           1      1        14          5           1
2010           0      1         5          5           8
2011           0      0        13         10           3
2012           0      0         1          3           4
2013           0      0         1         11           4
2014           0      0         0          3           1
2015           0      0         1          0           4
2016           0      0         2          3           1
2017           0      0         1          7           4
2018           0      0         3          0           0
2019           0      0         2          0           3
2020           0      0         0          0           2
verdict    CHANGED  FADED  PERSISTS  UNDECIDED  UNTESTABLE
row_0                                                     
outside          0      1        56         23          22
temperate        0      0        14         12           9
unknown          1      1        26         43          14
```
