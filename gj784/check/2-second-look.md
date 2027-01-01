GJ 784 — SUPPORTED. Strong independent support for the 2019 candidate.
Batch — reproduce 11 NOT SEEN and four SEEN under the implemented windows.
GJ 361 — UNDECIDED.

**GJ 784.** Independent ASAS search over 2.2–80 days, 508 nights, lowest-scatter aperture. Quadratic detrending gives 21.179 days, 4.95 mmag. Annual offsets give 21.156 days, 6.7% variance versus 1.0% at 19.976. Two of 2,000 five-observation block sign flips beat the maximum. Other apertures peak elsewhere. [Tuomi A.51](https://arxiv.org/pdf/1906.04644) already reports 21.18 days and uses the same 39 early HARPS nights. The locked ESPRESSO prediction is the strongest independent check.

I integrated a shared quasi-periodic noise model with two scrambled Sobol runs, including lifetimes to 30,000 days and extra sampling near 3P. I counted only the central orbital frequency cell with its full 1.1–200 day log-prior penalty. With 4 m/s extra infrared noise, ln B is 10.0–10.7 for rotation 15–32 days, 10.0–10.1 for 20.2–22.2, and 3.3–3.4 at exactly 3P. The supplied “exact” run averages 19.93–20.02 days. Without infrared inflation, broad ln B remains 6.9–7.4 but exact drops to 0.2–0.3. Weakest point is that activity at precisely 3P remains viable under plausible noise choices. Around 65–72% of that null's weight needs coherence above 9,000 days.

**Batch.** SEEN are GJ300, 361, 388 and 880. NOT SEEN are GJ251 b/c, 3325, 406 c, 411 (9.87 days), 49, 514, 555, 581 (66.77 days), 725B and 846. All requested star identities and Table 3 central P,K agree after the southern GJ725B override. Remove A's 11-day control and add GJ514's missing 140.43-day control. Neither flips the implemented verdict. Period errors are upper 99% bounds, and code substitutes 20% for K uncertainty. Symmetrizing GJ514 to the larger error admits 15.13 days and flips it to SEEN. GJ581 is sensitive to rounding the control periods.

Replacing fitted waves with published sinusoids at 180 phases, fixed residual weights, 2,000 comparison periods, recovered 100% except GJ251c (10%, comparison windows nearly overlap), GJ388 (66%), GJ581 (78% with refined controls). NOT SEEN tests the central amplitude only.

Prior contradictions include [GJ251 both and GJ411](https://www.aanda.org/articles/aa/pdf/2020/11/aa38820-20.pdf), [GJ406](https://www.aanda.org/articles/aa/pdf/2021/08/aa40605-21.pdf), [GJ514](https://www.aanda.org/articles/aa/pdf/2022/10/aa43522-22.pdf), [GJ581](https://arxiv.org/abs/2407.11520). [GJ725B](https://arxiv.org/pdf/2601.22815) has intermittent seasonal power near 91 days. No explicit withdrawal found for the rest in a quick search.

**GJ 361.** HARPS and CARMENES phases agree at both aliases. At 26.80 days HARPS Hα and CARMENES line width show nominal p=.006 and .007 before multiple testing. Neither distinguishes the cause. A 33-day estimate alone cannot settle it.
