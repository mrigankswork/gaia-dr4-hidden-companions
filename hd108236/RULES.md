# HD 108236: rules, written before any HARPS velocity of this star was measured
Seen so far: only the archive's own velocities for 41 ESPRESSO spectra, in a one-line sieve (K: b 2.1+-0.6, c 2.7+-0.6, d 1.1+-0.6, e -0.4+-0.6, f 0.1+-0.7 m/s). HARPS: nothing.

Model: five planets with period and dip time fixed to the published transits, circular; one offset per instrument and per HARPS run block; star spots as a Gaussian process if the star shows rotation, otherwise extra scatter only.

A planet counts as WEIGHED only if all of these hold:
1. K is at least 4 times its error, where the error is the larger of (a) the fit's own and (b) the scatter of K for made-up planets of the same size put into the data at 200 random dip times.
2. HARPS alone and ESPRESSO alone agree within 2.5 sigma.
3. The first and the second half of the data agree within 2.5 sigma.
4. The result moves by less than 1.5 sigma between the two noise models and between two ways of measuring the velocities.
5. At most 1 in 1,000 random dip times (same period) fits as well.
Otherwise we give an upper limit (95%). All five planets are reported whatever happens.
Thu Dec 31 22:15:56 UTC 2026
