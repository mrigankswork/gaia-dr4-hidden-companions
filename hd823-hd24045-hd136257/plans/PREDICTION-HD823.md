# HD 823: what CORALIE alone says HARPS and NIRPS must show (written before their speeds were looked at)
2 Jan 2027. Seen so far of those data: the first two HARPS values (16.4739 and 16.4741 km/s, two days apart) and four NIRPS values in the file
header check (MJD 60519 16.4895, 60486 16.4919, 60463 16.5117, 60666 16.4679). No fit, no plot.
Orbit from CORALIE only (126 nights, 2001-2024; HARPS and NIRPS not used): see numbers printed below by exo/pred823.py.
Rule. PASS for an instrument if (1) the straight-line slope of its nightly speeds lies inside the 95 % range predicted by "all CORALIE", widened by the
measured slope's own 2-sigma error, and (2) the speeds are better described by the predicted curves (mean likelihood over the draws, free zero
point, free jitter) than by no change at all, ln odds >= 3. UNDECIDED if the predicted slope is smaller than 2 x the measured slope's error.
Nights: HARPS DRS 3.8 speeds as in ESO's files; NIRPS nirps/3.2.6 telluric-corrected profile speeds, errors as given; 5-sigma clip once.
HARPS 48 nights MJD 60208-60927
  all CORALIE slope m/s/yr -5.15 (95% -6.13 to -4.16)
  without 1998-2007 slope m/s/yr -4.40 (95% -5.78 to -3.11)
  2014-2024 only slope m/s/yr -8.14 (95% -13.03 to -5.02)
NIRPS 43 nights MJD 60208-60927
  all CORALIE slope m/s/yr -5.14 (95% -6.12 to -4.16)
  without 1998-2007 slope m/s/yr -4.38 (95% -5.75 to -3.09)
  2014-2024 only slope m/s/yr -8.16 (95% -13.07 to -5.01)
