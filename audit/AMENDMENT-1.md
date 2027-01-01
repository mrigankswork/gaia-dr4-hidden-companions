# Amendment 1 (1 January 2027, after the two fake-planet controls, before any real verdict was computed)

The no-planet control FAILED as first written: 9 of 200 fake periods came out PERSISTS (4.5%, limit 1%), and 13.5% had p0 <= 0.001. Reason: p0 compared the amplitude in the data with amplitudes in residuals from which the tested signal had been removed. With few nights the removal eats much of the noise, so the comparison is unfair.
The injected-planet control passed: 1 of 200 FADED (0.5%, limit 1%). That one (GJ 3470, scatter 24 m/s, K 13 m/s) had no power: pure noise reaches the published K.

Changes
1. p0 is now the share of the 2000 trial periods that fit the SAME data (tested signal left in) at least as well as the published period. "Fit" is the drop in chi-square, not the amplitude. This is the "wrong orbits" test used for HD 108236.
2. FADED and CHANGED also need power: the median recovered amplitude of the injected published planets (h1) must be larger than 95% of the noise amplitudes (h0). Otherwise UNDECIDED.
p1 and everything else stay as they were. Both controls are run again with new seeds.
