# Corrections after the blind referee's report (2 Jan 2027). The rule itself is unchanged.
1. Part B promised 20,000 unrelated orbits; the code drew 4,000. Now 20,000. Effect: HD 823 1.06 % (limit 1 %): it narrowly MISSES the frozen limit in
   that draw, and 0.92-0.94 % with a finer integration. HD 823 is therefore "borderline" in part B, not a clean pass.
2. The weights of Exopost's draws were summed over all companions of a draw (sum 1.4-1.7). Score B is thus a score, not a normalised ln odds;
   normalised values: HD 823 2.77, HD 24045 3.39, HD 136257 -11.4. Both are now printed.
3. The plan said: correct a CORALIE speed whose Earth-motion correction is off by more than 2 m/s. The code only printed the difference. Now applied
   (HD 136257: 4 nights; HD 361, HD 35676: 1-2 each).
4. Period limit 100-15,000 d and e < 0.9 now enforced in the orbit search, not only in the scan.
5. Shuffles now use the same period grid as the data.
