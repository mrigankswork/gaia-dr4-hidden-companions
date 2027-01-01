# GJ 784: do star spots make the 6.66 d signal?  Locked 1 January 2027, 23:20 IST, before measuring any 6.66 d brightness change in TESS
TESS was opened earlier tonight only to look for transits; the brightness change at 6.66 d was not measured.
Spot model (Aigrain et al. 2012, FF'): velocity swing = a x (2 pi R / P) x about 1, a = relative brightness swing. With R = 0.58 Suns and P = 6.6585 d the factor is 4.4 km/s, so K = 4.9 m/s needs a = 1.1 parts per thousand; allowing a factor 2 for geometry and for TESS's redder band, a >= 0.55 ppt (TESS red band already included).
Planet: a below 0.05 ppt.
Test: in each TESS sector (67, 94, 105), both light curves (SAP and PDCSAP), fit a sine at 6.6585 d plus one offset and slope per orbit; error from the scatter of 60 other periods between 4 and 9 d; recovery checked by adding a 1.1 ppt sine.
PASS (spots disfavoured): 95 per cent upper limit below 0.55 ppt in sector 67, which overlaps the velocity nights of 2023, in PDCSAP, and the added sine recovered at 70 per cent or more.
FAIL: a >= 0.55 ppt detected at 3 sigma in sector 67 with the same period. Otherwise UNDECIDED.
Limit of the test: bright plage regions can shift lines with little brightness change; this test does not exclude them.
