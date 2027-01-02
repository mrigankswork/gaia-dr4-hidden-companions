# Amendment 1 to PLAN.md, 2 January 2027, 19:58 IST. Written before any solar spectrum was measured
Status under the locked rule so far: D (May - March) is +90 +- 5 (green), +75 +- 5 (red) before the inner planets (-8.5). HD 9407 passes (+5, -1 m/s, Feb to June).
HD 127334 fails the 8 m/s limit in green (+18 to +24, Feb 28 to May) and is at +0 to +11 in red. So the locked rule is NOT met as written: UNDECIDED.
Extra check, chosen because Keck takes solar spectra through the same spectrograph every day: one 12 s solar spectrum at local noon on 7 March (KP.20250307.80340.61) and on 18 May
(KP.20250518.78678.58), i.e. 13-16 hours from our TOI-1260 exposures; a second May day (KP.20250517.78619.94) shows the repeatability. Same code (rvm.py), true speed of the Sun from the ephemeris.
D_sun = Sun(18 May) - Sun(7 March), per colour. Corrected D = D - D_sun - 8.5 (inner planets).
PASS of the amended rule: corrected D >= 30 m/s in green AND in red separately, the two agree within 3 errors, and B >= 3 with noise hypot(10.8, |Sun 17 May - Sun 18 May|, 5).
If |D_sun| > 40 m/s the zero point is too unstable to use and the result stays UNDECIDED whatever the corrected D is. Both outcomes (locked rule, amended rule) will be reported.
