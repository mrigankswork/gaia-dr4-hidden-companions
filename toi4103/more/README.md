# Scripts behind the other numbers

These are working scripts, kept as they were run. They read files by local names and are here so that every number can be traced, not as a polished package. The main results are repeated by `../recheck.py` and `../orbit_history.py`.

| Script | What it does |
|---|---|
| `lib.py`, `joint.py`, `joint_m.py` | fit of Gaia's orbit and the speeds, and of the speeds alone |
| `null.py` | random orbits against the speeds (2 of 600) |
| `raw.py` | our fit of Gaia's 73 raw positions, `gaia_positions.csv` (ESA/Gaia/DPAC). It used 1.01 Suns; the README gives the weight for 1.05 |
| `transit.py`, `circ.py` | shape and times of the 2-minute crossings; the star's density on a round and on an oval orbit |
| `ttv.py`, `ttvpred.py`, `ffifit.py` | expected shifts, the prediction for 2019 and 2020, and the measurement of those crossings |
| `predict.py` | hides some nights and predicts them |
| `three.py`, `nogaia.py` | all data together; speeds and crossing times without Gaia |
