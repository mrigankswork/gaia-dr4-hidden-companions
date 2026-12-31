# Batch 2: rules and predictions fixed before opening any spectrum

Written on 1 January 2027 (India time). GitHub's push time for this commit is the outside timestamp. When this was pushed, we had read only the archive listing of these spectra (target name, time, exposure, signal-to-noise). None had been downloaded.

**Question.** For 18 stars, does the orbit that Gaia DR4 velocities give at the TESS period and dip time predict velocities in public ESO spectra that Gaia never saw?

**Which stars.** Every signal in `tables/scan_results.csv` that meets all of these, with no hand picking:
- not marked as a known planet or false positive on ExoFOP on 31 December 2026
- at least 3 nights of public FEROS or HARPS spectra
- scan score of at least 10, and above the same star's score at all four wrong periods
- fitted companion of 13 to 200 Jupiter masses
- companion radius at most 1.9 Jupiters, or unknown

22 stars pass. Three had been looked at before (TIC 63940954, 199735531, 170161682), which leaves 19. TIC 278825345 is listed but **not tested**: the archive names its neighbour, TIC 278825347, as the target. The score limit here (10) is far below the detection limit of the scan (34.1), so some of these signals may be false.

**Which spectra.** All public exposures in `exposures.csv`: 128, of which 120 belong to the 18 tested stars. The archive gives FEROS positions about 50 to 90 arcsec north-west of the star, whatever the star (18 to 32 arcsec for the 2018 spectra of TIC 349518800), so we rely on the target name and on that shared offset. Eight stars were observed under survey names (NOI-, HATS-, TOI-); for the three TOI and one of the NOI targets the HARPS positions agree to about 20 arcsec.

**Predictions.** `predictions.csv`, SHA-256 `66ea99bca96891eec4449a37f1a5bb9dd5d5b65504b44b350e82c09626bea3bf`. `predict.py` remakes the same file.

**How velocities will be measured.** Cross-correlation with the G2 line list, as in `code/measure_eso.py`, with the night's zero point taken from the oxygen lines of the Earth's atmosphere for FEROS. If a HARPS file already carries the observatory's own velocity, we use that. A spectrum is usable if the dip in the cross-correlation is at least 5 times its noise. This is decided without looking at the prediction.

**Verdicts** (`check.py`, pushed with this file). At least 3 usable spectra are needed.
- **Refuted:** the measured velocities as a set are less likely than 1% under the prediction, or they swing by less than a quarter of the predicted swing.
- **Confirmed:** not refuted, and a constant velocity is rejected at p < 0.0001.
- **Undecided:** anything else.

On 400 made-up orbits per star, drawn from the predictions, these rules say "confirmed" for 97.5%, "refuted" for 2.4% and "undecided" for 0.1%. On 400 made-up stars with a constant velocity they say "refuted" every time.

**What "confirmed" would mean.** The star moves the way a heavy companion on this orbit would move it. It would not mean the companion is new: several of these stars are already in other people's lists, and we will name those. A literature check was running while this was written, and none of its results had been read.

All verdicts will be reported, including refuted ones.
