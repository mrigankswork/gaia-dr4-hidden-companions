# CRIRES+ velocities of GJ 784, measured from the public spectra

The code and velocities were pushed in commit `285a930`, **before** they were compared with the predicted curve in [PREDICTION-2.md](../PREDICTION-2.md). The files in `CHECKSUMS.txt` have not changed since. The result is in the [main page](../README.md).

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

## Added after the curve was opened

- `crv_fix.py` and `nights_corrected.csv`: the frozen velocities are too high by the square of the Earth's motion divided by the speed of light, at most 2.5 m/s, because `crv.py` adds speeds where it should multiply shifts. A second AI model found this. The verdicts do not change.
- `crv_more.py` and `crv_nocell.py`: how much the result depends on single nights, pieces and settings, and the spectra without the gas cell. They run on the frozen velocities. In `crv_more.py` the error of the free-timing swing should read 1.22 m/s, not 1.14.
- The fake-planet check changed the assumed motion of the Earth. It shows that the code returns a real shift at full size. It does not show how often noise can imitate one.
