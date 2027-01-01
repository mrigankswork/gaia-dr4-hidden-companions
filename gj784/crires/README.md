# CRIRES+ velocities of GJ 784, measured from the public spectra

Written and pushed **before** the velocities were compared with the predicted curve in [PREDICTION-2.md](../PREDICTION-2.md).

- `crv.py` measures one piece of spectrum, `crv_run.sh h ip=h` runs the seven useful pieces, `crv_comb.py` combines them, `crv_test.py` holds the posted test.
- `spectra.csv`: one velocity for each gas-cell spectrum. `nights.csv`: one for each night. `CHECKSUMS.txt`: fingerprints of the frozen files.
- To run it again you need the reduced spectra from the ESO archive (file names in `spectra.csv`) and the gas-cell and air reference files from [viper](https://github.com/mzechmeister/viper). They are not copied here.

What was checked before opening the curve:

| check | result |
|---|---|
| nights with a gas-cell spectrum | 39, of which 11 are not in the 2025 paper |
| error of one spectrum, from the scatter between pieces | 5.0 m/s |
| repeats within one night | differ by 2.7 m/s (6 spare values) |
| two halves of the spectrum against each other | differ by about what 5 m/s predicts |
| fake planet of 4.94 m/s added to the spectra | 100 % comes back |
| expected error of the swing, all nights | 1.28 m/s, so a true planet of 4.94 m/s should stand out by 3.9 errors |
| expected error of the swing, 11 new nights | 3.34 m/s, so the new nights alone are too few |

Six settings were tried (blur shape, wavelength scale, smoothing, background). All gave nearly the same internal agreement. The one with a free lopsided blur was slightly the best and was kept. Four of the eleven pieces of spectrum were dropped because their scatter was 70 to 220 m/s.
