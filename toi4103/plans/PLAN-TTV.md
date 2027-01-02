# Test of the transit times of 2019-2020 (written 2 January 2027 before these transits were measured)
Data: TESS-SPOC full-frame light curves, sectors 18, 19, 20, 24, 25, 26 (30-minute points). Each transit is fitted with the shape from the 2-minute data; only its time and depth are free. Transits with data missing on one side or less than half covered are left out by code.
Prediction: ttv_prediction.csv (joint orbit from Gaia and NEID, aligned nodes, no timing of 2019-2020 used). Both models get their average period and zero point only from the 18 transits of 2021-2024.
PASS: the joint orbit has a lower chi2 than the straight line by 4 or more on the new transits (prediction errors included for both). FAIL: the straight line is better by 4 or more. Otherwise UNDECIDED.
Note: the error column was first a plain standard deviation, ruined by one failed simulation; it was replaced by the 16-84 % half width before the transits were measured.
