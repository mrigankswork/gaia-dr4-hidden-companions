# Extra outer planets around known planet hosts (written 2 Jan 2027, before any CORALIE speed of these stars was looked at)
Exopost's most likely companion is of planet mass and far from every known planet for these hosts with >= 40 CORALIE nights (hosts.csv):
main: HD 216770 (4.8 Jupiters at 10.6 AU; known b 0.46 AU), HD 128356 (6.3 at 18.5; known b 0.87 AU), HD 4208 (1.3 at 3.5; known b 1.66 AU).
side: HD 19994 (12.9 at 27.9; the star has a stellar companion, so a drift proves nothing). Not used: hosts where Exopost only misplaces a known planet.
Data: as in CENSUS-PLAN.md (nightly means, fault nights dropped, zero points C98 -51, C14 +2.5, C24 +8 m/s, each free within +-20 m/s), plus public HARPS/Keck speeds.
Test. Model 0: known planet(s), refitted near the published period, + zero points. Model 1: the same + one outer orbit (1,000-60,000 d, e < 0.9).
 A. ln likelihood gain of model 1 (with jitter) >= 15, and above all of 100 sets made by shuffling the residuals of model 0 within each instrument.
 B. Joint fit of positions + speeds: mass and period inside the 95 % range that positions alone give, and position chi-square not worse by more than 6.
 C. Gain in A survives adding line width and bisector as linear terms (>= 10), and the long signal is not copied by width, bisector or contrast (|r| < 0.5).
PASS = A, B and C. A gain that a straight line explains equally well (within 3) is called "drift", with limits on mass only.
Prior claims are searched before anything is called new.
