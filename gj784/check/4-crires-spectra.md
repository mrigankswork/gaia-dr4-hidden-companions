ACCEPT WITH CHANGES

**Freeze.** All six SHA-256 hashes pass. All four working scripts match byte for byte. Recombining the seven pieces reproduces all 45 spectra to printed precision. The working nightly CSV has the same numbers and omits the paper flag. The origin/main reflog records rules c884314 at 00:19:38 and freeze 285a930 at 00:37:57 IST. The local test output dates to 00:38:01. No result commit yet. Git cannot establish first viewing.

**Independent fit.** I fitted one offset and the fixed curve with extra variance by restricted maximum likelihood. From the rounded CSV, C gives 3.405 ± 1.189 m/s (39 nights, 2.86σ), D 5.893 ± 3.063 (11, 1.92σ). Both are UNDECIDED. D lacks the planned sensitivity. Night jackknife errors are 1.28 and 3.48. The quoted errors look plausible for independent nights, slightly optimistic for D. Equal weights with residual errors give 3.69 ± 1.20 and 6.50 ± 2.87. C crosses 3σ only in this sensitivity check. I reproduce 6/2,000 using null-fit weights (threshold 3.46 m/s). This is a random-curve comparison, not a spot false-alarm probability.

**Extraction.** The sign, UTC midpoint and light-time conversion look right. In crv.py:43,69 use log1p(rv/c) − log1p(berv/c) for Astropy’s multiplicative correction. Subtracting the leading BERV²/c term (up to 2.48 m/s) gives C ≈ 3.54 ± 1.25 and D ≈ 5.86 ± 3.34. Keep the frozen results. The joint template can correlate nights. Line 23 changes BERV, so recovery checks response to an imposed shift, not independent pixel injection or false signals. For order 3 detector 1 I rebuilt the template from cell-free FITS alone and fitted shifts with shared calibration and blur. Across 39 nights r = 0.974, centered difference RMS 4.45 m/s. My scatter was larger (11.9 vs 8.0). In crv_more.py:17 propagate both coefficients and covariance. Free timing gives 3.50 ± 1.22 m/s and 8 ± 19°.

**Wording**

a) Revise. “C narrowly misses the posted threshold. It supports an on-time signal but does not distinguish a planet from spots.”

b) Drop “mostly.” “The figure gave 1.0 ± 1.4 m/s. Omitting the night whose mean was inferred gives 2.0 ± 1.3.”

c) Accept as an overall candidate assessment. CRIRES+ alone is inconclusive.

d) Revise. “The 2.2 μm swing is 0.69 ± 0.26 of the combined HARPS, ESPRESSO and NIRPS swing. Both equal amplitude and an assumed half-strength spot signal are compatible.” The reference includes infrared data.
