# TOI-1260: can public Keck spectra confirm Gaia's outer giant? Locked before any Keck speed was measured
2 January 2027. Gaia's team lists the outer companion as a candidate (Gaia-ASOI-00114) and calls it "possibly spurious" for want of a speed trend. Not our discovery:
also in Dai+2026, Claire Wang (Sciscape, 4 Dec 2026) and the Skydex census of known hosts (20 Dec 2026).
Data: KPF reduced spectra (KOA, public since September and November 2026): 23 exposures on MJD 60741, 23 on 60813, 1 on 60855. HARPS-N: 33 published speeds (Georgieva+2021).
Gaia's raw positions alone (gpost.py): ln Bayes orbit/none 54.8; K 79 m/s (64-110). Gaia can't tell the sign. Change of the star's speed:
March -> May 2025: size 23 m/s (68 %: 7-40, 95 %: 2-61). March -> June: 34 m/s (12-62). Chance that March -> May is below 10 m/s: 23 %.
Noise allowed: star's own activity 7 m/s per night, instrument 3 m/s per night: 10.8 m/s on a difference. Inner planets b, c, d taken out with the published orbits.
Speeds: cross-correlation of each night against the star's own mean spectrum, green and red chip apart; standards HD 127334 and HD 9407 through the same steps.
RULE. D = May - March. B = ln of (mean over Gaia's draws, both signs, of Normal(D | +-D_gaia, 10.8)) / Normal(D | 0, 10.8).
SUPPORTED if |D| >= 30 m/s, B >= 3, green and red agree within 3 errors, and the standards move by less than 8 m/s. CONTRADICTED is not possible with these nights
(B cannot go below about -1). Everything else: UNDECIDED. June's single spectrum and the HARPS-N speeds are reported as extra, and enter a joint fit only afterwards.
