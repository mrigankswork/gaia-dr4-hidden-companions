# Blind check by a second AI model (Gemini 4 Neon)

The model got the speeds of five stars with the names removed and the dates shifted. It was told that some stars were made up, with or without planets, but not which. The made-up stars have the same nights as the real ones, and no extra data, so a close look at the files could have hinted at it. It was told not to use that. It wrote step 1 from the speeds alone, and used brightness, line shapes and colours only after that (step 2). Its text is unchanged below.

| Name in the test | What it was |
|---|---|
| star_A | a real star of a cluster without a known planet signal |
| star_B | JS 142 |
| star_C | JS 196 |
| star_D | made up: the nights of JS 142 with spots only |
| star_E | made up: the nights of JS 196 with spots only |

An AI model working on the same data is not independent confirmation.

---

# Step 1 Blind RV Search Results (Pre-Step-2)

All analyses below were performed strictly on `step1/star_A.csv` through `step1/star_E.csv` before inspecting `step2/`, following the pre-registered criteria in `PLAN.md`. For every star, we searched 2–1,500 days using an exact Quasi-Periodic Gaussian Process (QP-GP) + dataset zero-point offsets + white jitter, jointly refitting all GP hyperparameters and offsets with and without each orbit, and calibrated false-alarm probabilities (FAP) with $N_{\text{sim}} = 500$ noise-only realizations processed identically to the real data.

---

## Summary Table

| Star | $N$ (span, sets) | Step 1 Verdict | Candidate Period(s) | Strength $K$ (m/s) | Refitted $\Delta\ln L$ | MC FAP ($k/500$, cons.) | Split-Half $p$ ($|\Delta\phi|$) | Confidence |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **star_A** | 42 (457 d, 1) | **UNDECIDED** | $10.420$ d | $6.26 \pm 0.76$ | $11.17$ | $23/500$ ($0.048$) | $0.44$ ($5.6^\circ$) | Low–Mod (leaning sceptical) |
| **star_B** | 71 (1509 d, 1) | **ONE PLANET** | $76.40$ d (circ) / $76.24$ d ($e=0.27$) | $24.7 \pm 2.8$ / $27.4$ | $19.41$ (circ) / $23.79$ (ecc) | $0/500$ ($<0.0020$) | $0.81$ ($6.9^\circ$) | High (~95%) |
| **star_C** | 73 (1528 d, 3) | **TWO PLANETS** | $42.04$ d ($e=0.22$)<br>$113.85$ d ($e=0.22$) | $39.0 \pm 3.6$ (circ) / $46.0$ (ecc)<br>$37.3 \pm 2.3$ (circ) / $39.9$ (ecc) | $M_1$: $20.53$<br>$M_2$: $24.51$ ($+22.17$ ecc) | $M_1$: $0/500$ ($<0.0020$)<br>$M_2$: $2/500$ ($0.0060$)* | $0.37$ ($1.0^\circ$)<br>$0.12$ ($8.6^\circ$) | Very High (>98%) |
| **star_D** | 71 (1509 d, 1) | **NO PLANET** | *(best: $9.630$ d)* | *(12.7 ± 2.6)* | $8.58$ | $163/500$ ($0.327$) | $0.68$ ($8.2^\circ$) | High (~95%) |
| **star_E** | 73 (1528 d, 3) | **NO PLANET** | *(best: $4.522$ d)* | *(10.8 ± 2.3)* | $8.22$ ($M_2$: $19.41$) | $279/500$ ($0.559$)<br>($M_2$: $89/500$, $0.180$) | $0.92$ ($1.7^\circ$) | High (~95%) |

*\*For `star_C` $M_2$, the conservative fixed-$f_1$ MC pipeline yielded $\Delta\ln L_{21}=18.57$ with $2/500$ exceedances ($\text{FAP}=0.0060$); $0/500$ noise trials reached the jointly refitted circular $\Delta\ln L_{21}=24.51$ (MC max $= 22.37$).*

---

## Star-by-Star Assessment

### `star_A` — **UNDECIDED**
- **Null QP-GP ($M_0$)**: $\ln L = -135.30$ ($A = 8.88$ m/s, $P_{\text{rot}} = 9.454$ d, $\lambda_e = 32.4$ d, $\lambda_p = 0.814$, $s = 1.20$ m/s), beating white noise by $\Delta\ln L = 17.07$.
- **Top candidate ($M_1$)**: $P_1 = 10.4202$ d, $K_1 = 6.26 \pm 0.76$ m/s, refitted $\Delta\ln L_{10} = 11.17$ (eccentricity negligible: $e = 0.10$, $\Delta\ln L_{\text{ecc}-\text{circ}} = 0.61$). Next highest peaks are $7.43$ d ($\Delta\ln L = 9.00$) and $7.27$ d ($7.73$). No credible 2nd planet ($M_2$ best $\Delta\ln L_{21} = 6.26$ at $2.28$ d).
- **MC false-alarm test (500 sims)**: $23/500$ spot-noise realizations exceed $\Delta\ln L = 11.17$ (raw $4.6\%$, conservative $\text{FAP}_{\text{MC}} = 0.0479$; null median $7.99$, 95th percentile $11.11$, 99th percentile $13.11$).
- **Coherence & robustness**: Split-half agrees well (fixed-GP: H1 $K = 4.70 \pm 1.52$, $\phi = 134^\circ$; H2 $K = 6.96 \pm 1.04$, $\phi = 140^\circ$; $p = 0.44$, $|\Delta\phi| = 5.6^\circ$; refit-GP $p = 0.45$). However, leave-one-out drops $\Delta\ln L$ to $8.05$ when omitting night 10 (day $2276.48$, $v = +22.3$ m/s).
- **Why UNDECIDED**: Fails our pre-registered $\text{FAP}_{\text{MC}} < 0.01$ mark (landing right on the $5\%$ boundary), relies noticeably on a single high-velocity night in a small ($N=42$) sample, and sits only $+10.2\%$ away from $P_{\text{rot,GP}} = 9.45$ d (plausibly differential rotation or spot-evolution power). Confidence: low–moderate, leaning sceptical (~30–40% planet probability).

### `star_B` — **ONE PLANET**
- **Null QP-GP ($M_0$)**: $\ln L = -293.93$ ($A = 22.55$ m/s, $P_{\text{rot}} = 8.975$ d, $\lambda_e = 14.0$ d, $\lambda_p = 1.384$, $s = 0.0$ m/s).
- **Planet 1 ($M_1$)**: $P_1 = 76.400$ d circular ($K_1 = 24.67 \pm 2.76$ m/s, $\Delta\ln L_{10} = 19.41$), or eccentric Keplerian $P_1 = 76.241$ d, $K_1 = 27.35$ m/s, $e_1 = 0.273$, $\omega_1 = 67^\circ$ ($\Delta\ln L_{10} = 23.79$; $\Delta\ln L_{\text{ecc}-\text{circ}} \approx 3.5\text{--}4.4$, mildly favouring moderate eccentricity). Residual GP settles cleanly to $A = 10.5$ m/s, $P_{\text{rot}} = 9.37$ d, $\lambda_e = 35.9$ d, $\lambda_p = 0.59$.
- **MC false-alarm test (500 sims)**: $0/500$ noise-only realizations reach $\Delta\ln L = 19.41$ ($\text{FAP}_{\text{MC}} < 0.0020$; null median $8.35$, 99th percentile $13.82$, max $15.51$).
- **Coherence & robustness**: Excellent split-half consistency (fixed-GP: H1 $K = 22.6 \pm 4.3$, $\phi = 43^\circ$, 13.2 cycles; H2 $K = 25.1 \pm 3.9$, $\phi = 36^\circ$, 6.0 cycles; $p = 0.81$, $|\Delta\phi| = 6.9^\circ$; refit-GP $p = 0.31$). Leave-one-out minimum $\Delta\ln L = 18.10$ (median $19.36$). Far from $P_{\text{rot}} \approx 9.3$ d and its harmonics, and single dataset (no offset step).
- **Second-planet check ($M_2$ vs $M_1$)**: Top residual peak at $P_2 = 6.838$ d ($K_2 \approx 9.3$ m/s, $\Delta\ln L_{21} = 10.90$ after eccentric $P_1$). In 500 simulations drawn from $M_1$, **$85/500$ exceed $\Delta\ln L_{21} = 10.90$** ($\text{FAP}_{\text{MC},21} = 0.172$; null median $9.22$, 95th percentile $12.48$). Rejected as spot noise.
- **Confidence**: High (~95% for ONE PLANET, pending Step 2).

### `star_C` — **TWO PLANETS**
- **Null QP-GP ($M_0$)**: $\ln L = -342.52$ ($A = 38.10$ m/s, $P_{\text{rot}} = 9.610$ d, $\lambda_e = 10.0$ d, $\lambda_p = 1.500$, $s = 0.0$ m/s) across 3 datasets (`ds1` $n=12$, `ds2` $n=4$, `ds3` $n=57$).
- **Planet 1 ($M_1$)**: Circular $P_1 = 42.133$ d ($K_1 = 39.03 \pm 3.64$ m/s, $\Delta\ln L_{10} = 20.53$); $0/500$ MC noise realizations exceed $20.53$ ($\text{FAP}_{\text{MC}} < 0.0020$; null median $8.86$, 99th percentile $13.63$, max $18.07$). Split-half: H1 $K = 35.5 \pm 5.6$ ($\phi = 161^\circ$), H2 $K = 46.4 \pm 5.3$ ($\phi = 160^\circ$), $p = 0.37$, $|\Delta\phi| = 1.0^\circ$. LOO min $\Delta\ln L = 18.30$.
- **Planet 2 ($M_2$)**: Circular $P_2 = 113.55$ d ($K_2 = 37.28 \pm 2.26$ m/s, jointly refitted $\Delta\ln L_{21} = 24.51$, fixed-$f_1$ $\Delta\ln L_{21} = 18.57$). In 500 MC realizations from $M_1$, only $2/500$ exceed the conservative fixed-$f_1$ score ($\text{FAP}_{\text{MC},21} = 0.0060$, p99 $= 14.40$) and $0/500$ exceed the jointly refitted circular score $24.51$ (max $= 22.37$). Split-half (fixed-GP): H1 $K = 32.1 \pm 4.5$ ($\phi = 177^\circ$), H2 $K = 42.0 \pm 3.5$ ($\phi = 186^\circ$), $p = 0.123$, $|\Delta\phi| = 8.6^\circ$ (refit-GP $|\Delta\phi| = 0.2^\circ$, slight amplitude tension $p=0.046$ under circular model because orbit is eccentric). LOO min $\Delta\ln L_{21} = 24.58$.
- **Joint 2-Keplerian fit & $M_3$ check**: Fitting both orbits as eccentric Keplerians increases $\ln L$ by **$+22.17$** over 2 circular orbits ($\ln L = -275.31$, total $\Delta\ln L = 67.22$ over $M_0$):
  - Planet 1: $P_1 = 42.037$ d, $K_1 = 46.0$ m/s, $e_1 = 0.220$, $\omega_1 = 196^\circ$
  - Planet 2: $P_2 = 113.848$ d, $K_2 = 39.9$ m/s, $e_2 = 0.220$, $\omega_2 = 263^\circ$
  - Residual GP drops cleanly to $A = 13.1$ m/s, $P_{\text{rot}} = 9.70$ d, $\lambda_e = 87.2$ d, $\lambda_p = 0.62$.
  - Crucially, the apparent $P_3 = 21.00$ d peak ($\Delta\ln L_{32} = 16.05$ after 2 circular orbits) **completely disappears** once $P_1$ is eccentric (confirming it was the $P_1/2$ eccentric harmonic). The highest remaining peak after 2 Keplerians is $P_3 = 4.908$ d ($\approx P_{\text{rot}}/2$, fixed-GP $\Delta\ln L = 6.57$, refitted $\Delta\ln L_{32} = 10.02$ with $\lambda_e$ pegged at $200$ d), consistent with spot noise.
- **Confidence**: Very high (>98% for TWO PLANETS; Step 2 needed to verify dataset-offset independence, chromaticity, and activity indicators).

### `star_D` — **NO PLANET**
- **Null QP-GP ($M_0$)**: $\ln L = -289.11$ ($A = 22.06$ m/s, $P_{\text{rot}} = 8.920$ d, $\lambda_e = 25.4$ d, $\lambda_p = 1.339$, $s = 0.0$ m/s), strongly favoured over white noise ($\Delta\ln L = 31.45$).
- **Top candidate ($M_1$)**: $P_1 = 9.6295$ d ($K_1 = 12.7 \pm 2.6$ m/s, $\Delta\ln L_{10} = 8.58$), embedded in a broad forest of rotation-band peaks ($8.23$–$9.91$ d) straddling $P_{\text{rot,GP}} = 8.92$ d.
- **MC false-alarm test (500 sims)**: $163/500$ noise-only realizations exceed $\Delta\ln L = 8.58$ ($\text{FAP}_{\text{MC}} = 0.327$; null median $7.79$, 95th percentile $11.42$).
- **Confidence**: High (~95% for NO PLANET).

### `star_E` — **NO PLANET**
- **Null QP-GP ($M_0$)**: $\ln L = -314.84$ ($A = 25.25$ m/s, $P_{\text{rot}} = 9.447$ d, $\lambda_e = 27.3$ d, $\lambda_p = 1.047$, $s = 0.0$ m/s), beating white noise by $\Delta\ln L = 27.54$.
- **Top candidate ($M_1$) & sequential $M_2$ check**: $P_1 = 4.5220$ d ($K_1 = 10.8 \pm 2.3$ m/s, $\Delta\ln L_{10} = 8.22$) lies directly in the $P_{\text{rot}}/2 \approx 4.72$ d harmonic band (forest at $4.46$–$5.01$ d). Adding a 2nd sinusoid at $5.279$ d raises $\Delta\ln L_{21} = 11.10$ ($\Delta\ln L_{20} = 19.41$), also flanking $P_{\text{rot}}/2$.
- **MC false-alarm test (500 sims, full $M_0 \to M_1 \to M_2$)**:
  - $M_1$ ($\Delta\ln L_{10} = 8.31$): $279/500$ exceedances ($\text{FAP}_{\text{MC}} = 0.559$).
  - Sequential $M_2$ ($\Delta\ln L_{21} = 11.10$, $\Delta\ln L_{20} = 19.41$): $31/500$ exceed $\Delta\ln L_{21}$ ($\text{FAP} = 0.064$) and $89/500$ exceed $\Delta\ln L_{20}$ ($\text{FAP} = 0.180$, p99 $= 24.35$).
- **Confidence**: High (~95% for NO PLANET).


---

# Blind RV Referee Report

## Final Verdicts
- **star_A**: **NO PLANET** *(Step 2 changed my mind: Step 1 `UNDECIDED` $\to$ `NO PLANET`)*
- **star_B**: **ONE PLANET** *(unchanged from Step 1)*
- **star_C**: **TWO PLANETS** *(unchanged from Step 1)*
- **star_D**: **NO PLANET** *(unchanged from Step 1)*
- **star_E**: **NO PLANET** *(unchanged from Step 1)*

**Did Step 2 change my mind?** Yes, plainly for **star_A** only. In Step 1 (`STEP1.md`), `star_A` was `UNDECIDED` due to a marginal $10.42$ d peak ($\Delta\ln L = 11.17$, MC FAP $= 23/500 = 0.048$) sitting $+10\%$ from the GP rotation period ($9.45$ d). In Step 2, `line_asymmetry_ms` shows periodic power right at $10.420$ d ($F = 5.19, p = 0.010$), and the RV signal completely collapses under non-QP noise models ($\Delta\ln L = 0.68\text{--}0.84$ under white/SE/Matérn-3/2, $3.43$ under damped-cosine/SHO), proving it is model-dependent stellar-activity power rather than a planet. For **star_B** and **star_C**, Step 2 decisively reinforced the Step 1 detections (achromaticity, clean line shapes, independent photometric $P_{\text{rot}}$, single-dataset and leave-season-out survival). For **star_D** and **star_E**, Step 1 Monte Carlo calibration already ruled out planets ($\text{FAP} = 0.33$ and $0.56$; sequential $M_2$ on `star_E` $\text{FAP} = 0.18$).

---

## Planet Parameters & Uncertainties

Joint Keplerian + QP-GP maximum-likelihood fits ($1\sigma$ errors from the numerical Hessian / Laplace covariance; minimum masses $m\sin i$ computed for $M_\star = 0.92\,M_\odot$ for `star_B` and $0.85\,M_\odot$ for `star_C`):

| Planet | Period $P$ (d) | Strength $K$ (m/s) | Eccentricity $e$ | $\omega$ (deg) | Min. Mass $m\sin i$ | Step 1 MC FAP |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **star_B b** | $76.24 \pm 0.12$ | $27.35 \pm 2.46$ | $0.273 \pm 0.088$ | $67 \pm 16$ | $0.519 \pm 0.041\,M_{\text{Jup}}$ ($165 \pm 13\,M_\oplus$) | $0/500$ ($<0.0020$) |
| **star_C b** | $42.037 \pm 0.021$ | $46.02 \pm 2.78$ | $0.220 \pm 0.054$ | $196 \pm 11$ | $0.689 \pm 0.038\,M_{\text{Jup}}$ ($219 \pm 12\,M_\oplus$) | $0/500$ ($<0.0020$) |
| **star_C c** | $113.85 \pm 0.24$ | $39.85 \pm 1.99$ | $0.220 \pm 0.057$ | $263 \pm 14$ | $0.832 \pm 0.041\,M_{\text{Jup}}$ ($265 \pm 13\,M_\oplus$) | $2/500$ ($0.0060$)* |

*Notes:* (i) For `star_B b`, a circular fit gives $P = 76.40$ d, $K = 24.67 \pm 2.76$ m/s, $m\sin i = 0.487\,M_{\text{Jup}}$; eccentricity improves $\ln L$ by $+3.5\text{--}4.4$ (moderate support for $e \approx 0.27$). (ii) For `star_C`, fitting both orbits as eccentric Keplerians improves $\ln L$ by $+22.17$ over two circular orbits ($\Delta\ln L = 67.22$ over $M_0$) and eliminates the $21.00$ d ($=P_b/2$) harmonic that appeared in circular residuals. *Conservative fixed-$f_1$ MC FAP $= 0.0060$; $0/500$ noise trials reached the jointly refitted circular $\Delta\ln L_{21} = 24.51$ (MC max $= 22.37$). (iii) `star_B`'s residual $6.84$ d peak ($\Delta\ln L_{21} = 10.90$) failed MC calibration ($85/500$, $\text{FAP} = 0.172$) and is rejected.

---

## Step 2 Verification Summary

- **Photometric rotation vs. planet periods**:
  - `star_B`: Brightness ($N=6023$, two segments: days $2018\text{--}2092$ and $3130\text{--}3180$) gives $P_{\text{rot,phot}} = 8.83$ d (ACF $r = 0.77$; $2P_{\text{rot}} = 17.67$ d) and LS cluster $8.93\text{--}9.08$ d, matching the RV GP ($9.37$ d). $P_b = 76.24$ d ($8.6\,P_{\text{rot}}$) is cleanly separated from rotation and its multiples/fractions.
  - `star_C`: Brightness ($N=6023$, days $2050\text{--}2124$ and $3162\text{--}3212$) gives $P_{\text{rot,phot}} = 9.47\text{--}9.53$ d (ACF $r = 0.84$; LS $9.42$ d), matching the RV GP ($9.70$ d). Neither $P_b = 42.04$ d ($4.44\,P_{\text{rot}}$) nor $P_c = 113.85$ d ($12.0\,P_{\text{rot}}$) is a rotation harmonic.
- **Chromaticity (blue / green / red single exposures)**:
  - `star_B`: Raw colour file contains one catastrophic bad exposure (`day 2635.612`: $B=-1007$, $G=+699$, $R=-3011$ m/s). Removing this single $>5$-MAD outlier ($71/72$ kept) yields a strictly achromatic $76.24$ d signal: $K_B = 25.2 \pm 2.4$ ($\phi = 38^\circ$), $K_G = 24.4 \pm 2.3$ ($\phi = 35^\circ$), $K_R = 24.2 \pm 2.1$ m/s ($\phi = 41^\circ$); 3-band vector consistency $\chi^2(4) = 0.76, p = 0.94$ ($p = 0.9998$ under white+jitter), $K_B/K_R = 1.04$, and $B-R$ amplitude $K_{B-R} = 0.39 \pm 1.76$ m/s ($\Delta\ln L = 0.02$). Meanwhile, residual jitter drops from $13.1$ m/s (blue) to $9.9$ m/s (red), confirming spots are chromatic.
  - `star_C`: Strictly achromatic for both planets: `42.04 d` gives $K_B = 38.2 \pm 2.8$ ($158^\circ$), $K_G = 38.1 \pm 4.3$ ($166^\circ$), $K_R = 34.6 \pm 3.8$ m/s ($158^\circ$), $p = 0.65$, $K_{B-R} = 3.9 \pm 3.3$ m/s ($\Delta\ln L = 0.71$); `113.85 d` gives $K_B = 33.1 \pm 2.5$ ($179^\circ$), $K_G = 34.6 \pm 4.8$ ($181^\circ$), $K_R = 34.2 \pm 3.3$ m/s ($172^\circ$), $p = 0.89$, $K_{B-R} = 4.4 \pm 2.9$ m/s ($\Delta\ln L = 1.17$).
- **Line-shape indicators (width, asymmetry, depth)**:
  - Positive control: RV *residuals* correlate strongly with line asymmetry in `star_B` ($r = -0.58, p = 1.3\times 10^{-7}$) and with both width ($r = +0.33, p = 0.0044$) and asymmetry ($r = -0.31, p = 0.0068$) in `star_C`, proving the indicators trace spot noise.
  - Planet signals: Neither `star_B b` nor `star_C b, c` shows periodicity or correlation in width, asymmetry, or depth (all $p \ge 0.10$ for `star_B b`, all $p \ge 0.20$ for `star_C b, c`). By contrast, `star_A`'s $10.42$ d peak appears in `line_asymmetry_ms` ($p = 0.010$).
- **Transit search**: Predicted inferior-conjunction windows fall inside the photometry for `star_B b` (days $2022.3, 3165.9$), `star_C b` ($2073.1, 2115.1, 3166.0, 3208.1$), and `star_C c` ($2123.5$). No box-shaped transit dip is detected (local $5\sigma$ 4-hr depth limits $\sim 140\text{--}150$ ppm vs. $\sim 5{,}000\text{--}15{,}000$ ppm expected for a transiting $0.5\text{--}0.8\,M_{\text{Jup}}$ planet; apparent $\sim 200$ ppm detrending artifacts near days $2076.8$ and $3170.3$ in `star_C` are induced by nearby $+3{,}000\text{--}7{,}000$ ppm flares). Absence of transits is expected for non-edge-on orbits ($R_\star/a \sim 1\text{--}2\%$).
- **Adversarial falsification**:
  - *Aliases*: Every planet beats its 1-yr seasonal, lunar synodic ($29.53$ d), lunar sidereal ($27.32$ d), and 1-day aliases by $\Delta\ln L \ge 9.6$ (`star_B b`), $\ge 21.3$ (`star_C b`), and $\ge 12.6$ (`star_C c`).
  - *Dataset offsets*: `star_B` is a single dataset. In `star_C` (3 datasets; fitted offsets $+14.3, -39.6, -5.2$ m/s), restricting strictly to `ds3` alone ($N=57$) still yields $\Delta\ln L_{10} = 16.0$ ($K_1 = 38.1$ m/s) and $\Delta\ln L_{21} = 19.4$ ($K_2 = 35.9$ m/s), total $\Delta\ln L = 35.4$ — ruling out offset artifacts.
  - *Data ablation*: Dropping each night one-by-one gives $\min\Delta\ln L = 18.1$ (`star_B b`), $18.3$ (`star_C b`), $24.6$ (`star_C c`). Dropping each of the 6 observing seasons in turn retains $\Delta\ln L = 12.4\text{--}19.0$ (`star_B b`, $K = 23.6\text{--}25.3$ m/s, $\phi = 38^\circ\text{--}44^\circ$) and $\Delta\ln L = 34.1\text{--}44.2$ (`star_C b+c`, stable $K, \phi$).
  - *Alternative noise models*: Across White+jitter, SE-GP, Matérn-3/2, QP-Matérn-3/2, and Damped-Cosine/SHO kernels, `star_B b` holds $\Delta\ln L = 20.6\text{--}38.1$ ($K = 22.6\text{--}25.4$ m/s) and `star_C b+c` holds $\Delta\ln L = 38.0\text{--}55.8$ ($K_1 = 34.6\text{--}37.5$, $K_2 = 36.2\text{--}37.3$ m/s).

---

## Strongest Argument Against Each Planet
- **Against `star_B b` ($76.24$ d)**: No transit is detected in covered conjunction windows, so inclination $i$ (and true mass $m_p$) is unconstrained; additionally, $e = 0.27 \pm 0.09$ is only moderately preferred over circular ($\Delta\ln L \approx 3.5\text{--}4.4$) and could be slightly inflated by residual spot noise, and `line_depth` shows a weak, statistically insignificant hint at $76.2$ d ($p = 0.14$, $r = +0.20, p = 0.10$) that warrants keeping an eye on with more data.
- **Against `star_C b` ($42.04$ d)**: In Step 1 circular split-half tests, $K_1$ shifts slightly between halves ($35.5 \pm 5.6$ vs. $46.4 \pm 5.3$ m/s, though phases match to $1.0^\circ$, $p = 0.37$), and the small early subsets (`ds1` $n=12$, `ds2` $n=4$) have large fitted offsets ($+14$ and $-40$ m/s) that slightly shift the eccentricity/period estimate relative to `ds3` alone.
- **Against `star_C c` ($113.85$ d)**: `star_C` has a strong seasonal window near $365$ d and $113.85$ d is close to $1/3$ yr ($121.75$ d); its circular split-half amplitude also rose slightly in the second half ($32.1 \pm 4.5$ vs. $42.0 \pm 3.5$ m/s, though phase agreed to $0.2^\circ\text{--}8.6^\circ$), and $e_2 = 0.22 \pm 0.06$ depends partly on the sparse early seasons (`ds1`/`ds2`) and non-simultaneous photometry.

---

## What Could Not Be Tested
1. **True planet masses & dynamical stability**: Without transits or astrometry, $\sin i$ is unknown; long-term N-body dynamical stability of the moderately eccentric `star_C` pair ($P_c/P_b = 2.71$, $e \approx 0.22$) and mutual-inclination limits were not integrated.
2. **Simultaneous photometry and RVs**: The space-telescope light curves cover only two short windows (~75 d and ~51 d), with the second window ($>3129$ d) falling $>350$ d *after* the RV baseline ends, preventing simultaneous spot-model cross-checks during most RV seasons.
3. **Additional diagnostics for `star_A`, `star_D`, `star_E`**: No brightness or multi-colour RVs exist for `star_A` (and no Step 2 files exist for `star_D` or `star_E`), nor could we test long-period companions ($P > 1{,}500$ d), small planets ($K \lesssim 8\text{--}10$ m/s buried under $10\text{--}25$ m/s spot noise), or non-Gaussian/non-stationary spot evolution beyond our six tested covariance kernels.
