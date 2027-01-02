# Noise test, second version (written before running it, after the first version gave 5 of 400 for one untested noise recipe)
Fit the noise model with no planet to the real speeds (this inflates the noise, so the test is conservative). Draw noise settings from that fit. For each draw score the real speeds and made-up speeds with the same correlated-noise weighting, periods 100-2500 d. PASS if fewer than 1 in 1000 made-up sets reach the real score. Also the joint condition: both telescopes separately above half of their real scores with periods within 6 %.

Result of the second version: 1.7 in 1000 (4,952 of 2.88 million) reach the real score 14.3. This MISSES the mark of 1 in 1000. Kept and to be reported.

# Third version, written before running it
The second version uses noise fitted without a planet for everything, so the planet itself is counted as noise. Standard likelihood-ratio test instead: for the real set and for every made-up set (noise drawn from the no-planet fit, same nights), fit the noise twice, with and without a sine wave, and compare. 
 Test L: both telescopes, any period 100-2500 d. PASS if fewer than 1 in 1000 made-up sets reach the real gain (at least 3000 sets).
 Test C (confirmation of the 2019 claim): HARPS-N only, only periods 514-778 d, the 99 % range published in 2019 from the HARPS data. PASS if fewer than 1 in 1000 reach the real gain (at least 3000 sets). Extra: the time of highest speed predicted by HARPS must agree within 2.5 errors.
Both results are reported whatever they are. No further version will be made.

Result of the third version (22:05): see lrt_*.txt. L: 3150 sets, best 17.247 104.6. C: 3200 sets, best 12.765 651.1. Real gains 21.3 and 17.6.
Extra (timing): HARPS alone predicts the time of highest speed only to +-172 d; HARPS-N agrees within 0.6 errors. Weak test.
