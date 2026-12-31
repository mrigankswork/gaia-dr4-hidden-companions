# Blind ESO and Gaia orbit measurements

Both companions are likely **stars** if the dips trace the measured primaries' reflex orbits. TIC 63940954 is close to the hydrogen-burning boundary. Its joint mass varies from 0.0851 to 0.0863 solar masses across calibrations, with 2.7–5.1% below 0.080. TIC 199735531 is more securely stellar at 0.1175–0.1223. A background eclipsing binary, a hierarchical blend, a wrong period association or biased host masses could change this inference. Composition also affects the physical boundary. New spectra around the missing velocity extrema would be especially valuable for the second system.

## Dip-constrained fits

Entries give median [16th,84th percentiles]. Velocities are km/s, stellar ω is in degrees and mass is in solar units. Probabilities are percentages. A dash in a probability column means no hits in 19,200 correlated draws, not a measured zero. Small tail estimates are approximate. χ² and unweighted ESO RMS use the best fit.

### TIC 63940954

|Data, model|K|e|ω|Mass|<.075 %|<.080 %|χ²/dof|RMS|
|---|---|---|---|---|---|---|---|---|
|ESO A|6.92 [6.86,6.98]|0.269 [0.263,0.275]|299.3 [298.4,300.4]|0.0859 [0.0829,0.0888]|0.02|2.54|19.0/10|0.124|
|Gaia A|6.91 [6.04,7.79]|0.232 [0.167,0.311]|305.1 [290.4,330.9]|0.0861 [0.0749,0.0977]|16.20|29.71|40.7/31|—|
|both A|6.92 [6.86,6.98]|0.269 [0.263,0.274]|299.4 [298.4,300.4]|0.0859 [0.0829,0.0889]|0.02|2.68|59.9/44|0.124|
|ESO B|6.95 [6.83,7.07]|0.269 [0.257,0.281]|299.4 [297.0,302.1]|0.0862 [0.0829,0.0895]|0.03|3.21|4.4/10|0.114|
|both B|6.95 [6.84,7.07]|0.268 [0.256,0.280]|299.5 [297.2,302.3]|0.0863 [0.0830,0.0896]|0.04|2.92|45.3/44|0.115|
|ESO C|6.88 [6.78,6.97]|0.279 [0.268,0.289]|298.3 [296.5,300.4]|0.0851 [0.0819,0.0882]|0.06|5.54|2.2/10|0.068|
|both C|6.88 [6.79,6.98]|0.278 [0.267,0.288]|298.5 [296.6,300.6]|0.0851 [0.0820,0.0883]|0.05|5.14|30.7/44|0.068|

### TIC 199735531

|Data, model|K|e|ω|Mass|<.075 %|<.080 %|χ²/dof|RMS|
|---|---|---|---|---|---|---|---|---|
|ESO A|12.94 [9.91,20.89]|0.692 [0.592,0.813]|116.2 [107.7,128.8]|0.1593 [0.1337,0.2131]|—|—|4.0/2|0.109|
|Gaia A|7.53 [6.78,8.29]|0.619 [0.561,0.674]|93.3 [86.0,100.8]|0.0968 [0.0846,0.1093]|3.54|8.41|77.5/56|—|
|both A|8.68 [8.25,9.12]|0.533 [0.504,0.559]|102.6 [100.2,104.9]|0.1223 [0.1163,0.1285]|—|—|89.7/61|0.127|
|ESO B|12.15 [8.94,19.57]|0.673 [0.546,0.801]|114.0 [103.3,127.1]|0.1524 [0.1248,0.2040]|—|—|0.8/2|0.079|
|both B|8.44 [7.97,8.93]|0.524 [0.489,0.558]|99.9 [96.8,103.0]|0.1195 [0.1132,0.1261]|—|—|84.4/61|0.115|
|ESO C|9.26 [7.73,13.70]|0.580 [0.478,0.731]|102.3 [94.6,114.7]|0.1266 [0.1120,0.1595]|—|—|0.4/2|0.058|
|both C|8.32 [7.77,8.92]|0.528 [0.486,0.567]|97.6 [94.2,101.0]|0.1175 [0.1106,0.1245]|—|—|57.4/61|0.072|

## Measurement and checks

I normalized by a running 85th percentile and evaluated the weighted G2 mask in 100 Å blocks from 4400–6400 Å, excluding 5860–6000 and 6260–6320. A Gaussian fit within 11 km/s of the mean correlation peak gives each velocity. Internal errors use block scatter after removing persistent block offsets, divided by √N. The sampled ERR arrays were blank. Dates are UTC starts, BJDs use mid-exposure at La Silla. Astropy minus applied correction spans −0.112 to +0.123 for FEROS and is +0.005 for HARPS.

* **A** adds that difference to the measured RV (CSV correction) and adds independent nightly floors of 0.10 FEROS and 0.04 HARPS in quadrature. The first target's ESO χ² suggests this is optimistic.
* **B** retains the header correction and uses a 0.20 floor throughout.
* **C** checks drift by undoing the header shift and correlating 6867–6931 Å O₂ structure against the median first-target FEROS spectrum after subtracting broad smoothing. Four subbands give scatter s (standard error). Relative shifts span −0.45 to +0.26 for the first target. Two noisy second-target spectra give +2.57 and −2.37 with s ≥ 0.70, unreliable as direct corrections. I subtract w times the shift from A with w = 0.20²/(0.20² + 0.15² + s²), allowing for contamination. Added variance is 0.10² + (1−w)0.20², with a separate 0.16 HARPS floor and Gaia errors multiplied by 1.2. These are sensitivity assumptions. The small C residuals may reflect conservative errors.

No clear second peak appeared over −150 to +200 km/s. Beyond 22 km/s from the primary, the largest positive peak after differencing Gaussian smooths (2.5 and 14 km/s) was ≤3.4% and ≤6.7% of the primary respectively. These are peak ratios, not flux limits. FEROS Pearson r with RV for FWHM and shallow-minus-deep bisector (20–40 versus 60–80% depth) was −0.13,+0.19 and +0.41,−0.24 respectively. Six noisy spectra give little power. Faint or overlapping lines remain possible.

## Period ambiguity

Neither ESO series uniquely selects the dips. I scanned 1.5–400 d with weighted floating-mean Lomb–Scargle, then refined the top 55 peaks and dip frequency with free-phase eccentric fits (e ≤ 0.85, multiple periastron starts, linear velocity coefficients). This is a candidate search, not exhaustive odds.

* TIC 63940954 (14 visits) gives χ² 16.47 at 15.61536 d and 17.10 at 15.47825 d. Fixing only the dip period gives 18.61. The cycle count across the five-year gap is ambiguous.
* TIC 199735531 (6 visits) admits effectively exact six-parameter fits at 1.96858, 13.81767 and 20.92345 d among others. Fixing only the dip period gives χ² 2.96. The unconstrained fits have zero residual degrees of freedom.

## Inference

I fixed the supplied P and epoch, with ν + ω = 90° at the dip for positive receding RV. I converted valid, non-outlier Gaia times from TCB to TDB (35 and 60 visits). I fitted separate constant ESO and Gaia offsets, tying the lone HARPS point to FEROS with the stated uncertainty. Gaussian likelihood, uniform K (0–50), e (0–0.95) and angle, 48 stretch-move walkers around the best mode, 600 burn-in and 1,600 further steps thinned by four. I solved the full binary mass function at sin i = 1 with independent Gaussian host masses as supplied. Intervals condition on the ephemeris and error model. The second ESO-only posterior has a long, prior-sensitive high-K tail because it misses periastron. Its median is less reliable than the joint estimate. Gaia alone favors a lower mass there, and the joint A χ² shows extra scatter.

Reproduce in order with measure.py, check.py, reduce.py, orbit.py, periods.py and report.py. JSON suffixes 0/1/2 correspond to A/B/C. Arrays are 16/50/84 percentiles except best, which gives K, e and unwrapped ω in radians. JSON probabilities are fractions.
