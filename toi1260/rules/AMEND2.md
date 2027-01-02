# Control test for faint spectra, 2 January 2027, 20:14 IST. Written before any spectrum of this control star was downloaded or measured
Worry (Astra and we agree that it is the weakest point): a fault that acts only on faint spectra could fake TOI-1260's jump, because the Sun and the standard stars are bright.
Control: TOI-1184, an orange dwarf about as faint and cool as TOI-1260, with one small planet (swing of a few m/s) and no known trend. KPF observed it before the detector moved (11 February 2025) and after (18 May and/or 29 June 2025, same nights as TOI-1260).
Same code, same settings (rvm.py with MASK=1, show.py and ord2.py, 4,900 to 6,900 A, minus the Sun where a solar spectrum of the same days exists, otherwise minus the mean of the two standards).
RULE. If TOI-1184 changes by less than 30 m/s in the mean of the three colour bands (after the zero point), the faint-spectrum worry is answered. If it changes by more than 30 m/s in the same direction as TOI-1260, the TOI-1260 result is put on hold and not published.
Anything that makes the files unusable: no conclusion, and the page says so.
