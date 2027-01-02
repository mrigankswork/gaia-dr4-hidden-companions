REAL PLANET

# Independent Sceptical Review (`neon/REPORT.md`)

Analysis of 224 radial velocities (S1: $N=156$, 2013–2023, masks `M2`/`K5`; S2: $N=68$, 2008–2013; 15.35 yr), S1 order-by-order RVs, and 59 usable Gaia DR4 transits (517 CCDs) confirms **one planetary signal** at $P = 633.4 \pm 4.8\text{ d}$ ($m_p \sin i = 0.203^{+0.030}_{-0.028}\,M_{\rm Jup}$; Gaia 99.7% true mass $< 0.48\,M_{\rm Jup}$) alongside strong stellar rotation noise at $P_{\rm rot} \approx 18.4\text{–}19.0\text{ d}$ ($A \approx 5.0\text{ m/s}$). All pre-registered pass marks in `neon/PLAN.md` are met under correlated-noise (QP-GP) modeling; white-noise-only discrepancies are reported explicitly below.

## 1. RV Periodogram Search (1.1–5,000 d)

Custom multi-offset weighted GLS periodograms ($\Delta f = 1/(10T)$, fitting `S1-M2`, `S1-K5`, `S2` offsets jointly) with stratified offset-preserving permutation shuffles ($N_{\rm shuf}=1000$ raw; $500$ with $3\text{ m/s}$ jitter):

| Dataset | Iter 1 Peak $P$ (d) | Power ($K$, m/s) | Shuffle FAP | Iter 2 Peak $P$ (d) | Iter 2 FAP |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **S1 raw** (`M2`,`K5`) | **642.30** | 0.507 ($9.09\pm0.31$) | **0/1000 ($<0.001$)** | 454.61 ($K=3.34$) | 0.100 |
| **S1 jit=3 m/s** | **643.60** | 0.442 ($8.62\pm0.55$) | **0/500 ($<0.002$)** | 16.66 ($K=3.27$) | 0.022 |
| **S2 `RV_mlc_nzp` raw** | **634.21** | 0.521 ($6.14\pm0.25$) | **0/1000 ($<0.001$)** | **18.52** ($K=4.29$) | **0.004** |
| **S2 `RV_mlc_nzp` jit=3** | **632.72** | 0.533 ($6.32\pm0.52$) | **0/500 ($<0.002$)** | **18.27** ($K=4.29$) | **0.002** |
| **S2 `RV_drs_nzp` raw** | **634.39** | 0.562 ($6.39\pm0.26$) | **0/500 ($<0.002$)** | **18.26** ($K=4.58$) | **0/500** |
| **S1+S2 raw** (3 off.) | **636.34** | 0.486 ($7.84\pm0.20$) | **0/1000 ($<0.001$)** | 17.57 ($K=2.80$) | 0.047 |
| **S1+S2 jit=3 m/s** | **636.85** | 0.451 ($7.89\pm0.39$) | **0/500 ($<0.002$)** | 438.63 ($K=3.16$) | 0.016 |

The **~635 d signal** is decisively real ($\text{FAP}<0.001$ in S1, S2, and combined; 230–233 d and ~887 d are 1-yr aliases that vanish on pre-whitening). In a GP-conditioned 2nd-planet search across 1.1–5000 d (whitened $\chi^2=222.2$, $\text{dof}=219$), **no second coherent signal survives** (highest peak $1.123\text{ d}$, $\Delta\log\mathcal{L}=8.50$, $\Delta\text{BIC}=-0.77$, below expected noise max $\approx 9.9$).

## 2. Planet vs. Stellar Activity & Rotation Period

- **Rotation period**: **$P_{\rm rot} = 18.4\text{–}19.0\text{ d}$** — S2 `Halpha` GLS peaks at $18.35\text{ d}$ (power $0.564$, $\text{FAP}<0.002$), combined `Halpha` at $18.39\text{ d}$ ($\text{FAP}<0.002$; QP-GP $18.07\text{ d}, \lambda=38\text{ d}$), S1 `bis` at $18.63\text{ d}$ ($\text{FAP}<0.002$), S1 `fwhm` QP-GP at $36.80\text{ d}=2P_{\rm rot}$, and unconstrained RV QP-GP at $18.96^{+0.49}_{-0.36}\text{ d}$ ($\lambda=21.5\pm5.0\text{ d}$). This identifies the S2 ~18.3 d RV peak as stellar rotation, confirmed by its $4.0\sigma$ S2-vs-S1 mismatch ($K=6.15\pm1.05$ vs $0.97\pm0.90\text{ m/s}$) and $171^\circ$ ($4.1\sigma$) phase flip across S1 halves.
- **Activity vs. 635 d**: Accounting for the BJD 2456740 focus jump and masks (`M2_pre`, `M2_post`, `K5`), no combined activity indicator peaks near 635 d (global GLS $\text{FAP}=0.14\text{–}1.00$; S2 `CRX` $\text{FAP}=1.00$, $r=-0.17, p=0.17$). Under activity QP-GP models, $\Delta\log\mathcal{L}(635\text{ d})$ is small across all tracers (`contrast` $0.15$, `s_index` $0.64$, `CRX` $0.32$, `dLW` $1.35$, Comb `Halpha` $1.48$, Comb `CaHK` $1.82$, Comb `FWHM` $3.56$) vs. $+22.06$ in RV. *Flagged/failed checks*: (i) In `S1 M2_post`, raw RV correlates with `fwhm` ($r=-0.486, p=2.5\times10^{-6}$) and `contrast` ($r=-0.498, p=1.2\times10^{-6}$), driven by short-term activity/focus events (notably BJD 2459342–2459346 where `fwhm` dropped $-0.14\text{ km/s}$ and RV jumped $+20\text{ m/s}$); excluding those 5 nights leaves the 635 d GP fit identical ($\Delta\text{BIC}=-27.69, K=6.96\pm0.82$), and linearly detrending `fwhm` *strengthens* the planet ($\Delta\text{BIC}=-29.59, K=6.88\pm0.81$) while halving `S1-M2` jitter ($1.97\to1.13\text{ m/s}$). (ii) `S1 halpha` alone has a local $p=0.008$ ($\Delta\log\mathcal{L}=4.87$) bump at 635 d, but S2 `Halpha` is $140^\circ$ out of phase, cancelling to $\Delta\log\mathcal{L}=1.48$ ($p=0.18$) combined.
- **Chromaticity (`star_spectrograph1_by_colour.csv`, orders 18–67, 434–682 nm)**: Under QP-GP at $635.1\text{ d}$, Blue (460 nm) gives $K=6.47\pm1.43\text{ m/s}$ ($\phi=-0.84\pm0.18$), Green (527 nm) $6.47\pm1.26$ ($\phi=-0.97\pm0.18$), Red (622 nm) $8.81\pm1.09$ ($\phi=-0.97\pm0.11$, $8.1\sigma$). Blue$-$Red is $-2.34\pm1.80\text{ m/s}$ ($-1.30\sigma$); direct paired `(Blue$-$Red)` GP is $-1.70\pm1.16\text{ m/s}$ ($-1.46\sigma$); paired extreme bands `(446$-$652 nm)` give $-2.60\pm1.83\text{ m/s}$ ($-1.42\sigma$). Six-band constant-$K$ passes ($\chi^2=5.67, \text{dof}=5, p=0.34$), though an independent-band linear fit shows a mild $+2.28\sigma$ redward slope ($+1.81\pm0.79\text{ m/s/100 nm}$, opposite to dark-spot chromaticity).
- **Correlated-noise GP models (S1+S2, $N=224$)**: `M0_white` ($\log\mathcal{L}=-778.02, \text{BIC}=1588.5$) $\to$ `M0_QPGP` ($P_{\rm GP}=18.74\text{ d}$ found freely: $\log\mathcal{L}=-693.21, \text{BIC}=1440.5$) $\to$ **`M1_QPGP+Circ` (635.1 d)**: $\log\mathcal{L}=-671.15$, **$\text{BIC}=1412.65$** (**$\Delta\log\mathcal{L}=+22.06, \Delta\text{BIC}=-27.88$**, $K=6.97\pm0.83\text{ m/s}$, $8.4\sigma$). Alternative `M1_Matern32+Circ` gives $\Delta\text{BIC}=-53.91$. Adding eccentricity ($\text{BIC}=1420.2$) or a trend ($+0.39\pm0.27\text{ m/s/yr}$, $\text{BIC}=1416.2$) is disfavored. Replacing the planet with a second ~635 d magnetic-cycle GP (`M_doubleGP`, $\text{BIC}=1432.9$) pushes its coherence time to the upper bound $\lambda_{\rm cyc}=50{,}000\text{ d}$.
- **Temporal coherence & method disagreement**: Under QP-GP, 15.35-yr amplitude drift is $+0.008\pm0.171\text{ m/s/yr}$ ($+0.05\sigma, p=0.999$), S1 halves agree ($8.85\pm1.52$ vs $5.52\pm1.68\text{ m/s}$, $1.47\sigma$; $\Delta\phi=0.22\sigma$), and `S1-M2` vs `S1-K5` agree ($1.50\sigma, p=0.13$). **Disagreement between methods**: *white-noise* fits fail `S1-M2` vs `S1-K5` coherence at **$3.35\sigma$** ($p=0.0008$), show $1.97\sigma$ S1-vs-S2 $K$ tension, and infer $e=0.445$ and a $+0.67\text{ m/s/yr}$ trend—artifacts of treating dense 2021/2023 nights as independent despite correlated 18.9 d rotation noise.

## 3. Orbital Parameters & Inter-Telescope Agreement

Ensemble MCMC posteriors (analytic offset marginalization; $M_\star = 0.60\pm0.05\,M_\odot$; ensemble walker split-$\hat{R}\approx1.15\text{–}1.20$, verified $<0.1\sigma$ stable across independent parameterizations):

| Parameter | QP-GP + Keplerian | QP-GP + Circular (BIC-best) | White-noise Keplerian |
| :--- | :---: | :---: | :---: |
| $P$ (d) / $K$ (m/s) | **$633.40^{+4.82}_{-4.79}$** / **$6.98^{+0.93}_{-0.88}$** | $634.49^{+5.25}_{-5.31}$ / $7.15^{+0.84}_{-0.92}$ | 630.49 / 8.46 |
| $e$ / $\omega$ (deg) | **$0.177^{+0.165}_{-0.124}$** (95% $<0.446$) / $75^{+196}_{-38}$ | 0 (fixed) | 0.445 / 72.6 |
| $m_p\sin i$ ($M_{\rm Jup}$, $0.6\,M_\odot$) | **$0.204 \pm 0.027$** | $0.209^{+0.028}_{-0.027}$ | 0.227 |
| $m_p\sin i$ ($\pm0.05\,M_\odot$) | **$0.203^{+0.030}_{-0.028}\,M_{\rm Jup}$** ($64.6^{+9.5}_{-9.0}\,M_\oplus$) | $0.209^{+0.030}_{-0.029}\,M_{\rm Jup}$ | — |
| $a$ (AU, $0.6\,M_\odot$) | **$1.217 \pm 0.006$** | $1.218 \pm 0.007$ | 1.213 |

- **S1 alone vs. S2 alone**: **Consistent.** Free-period GP MCMC gives S1 $P_1=643.6^{+6.6}_{-7.0}\text{ d}, K_1=7.41^{+1.05}_{-1.16}\text{ m/s}$ ($\Delta\text{BIC}=-20.6$) vs. S2 $P_2=636.7^{+50.6}_{-41.1}\text{ d}, K_2=6.42^{+1.67}_{-1.76}\text{ m/s}$ ($\Delta\text{BIC}=-1.3$): $\Delta P=+7.0^{+41.5}_{-51.5}\text{ d}$ ($0.15\sigma$), $\Delta K=+1.00\pm2.07\text{ m/s}$ ($0.48\sigma$). At shared $P=635.1\text{ d}$ under GP: $\Delta K=+1.11\pm1.63\text{ m/s}$ ($0.68\sigma$), $\Delta\phi=-0.34\pm0.36\text{ rad}$ ($-0.95\sigma$), joint 2D $\chi^2=1.24$ ($p=0.54, 0.62\sigma$). (White-noise-only tension is $1.84\sigma$ joint, $1.97\sigma$ in $K$.)

## 4. Gaia DR4 Epoch Astrometry Constraints

Using the 59 transits with `used_by_agis_al == true` (517 CCDs; J2010.0 = JD 2455197.5 TCB verified to $2.16\text{ s}$ Roemer RMS; $\text{AL}=\sin\psi\,\Delta\alpha^*+\cos\psi\,\Delta\delta$ verified to $0.0058$ in `parallax_factor_al`):
- **5-param baseline (J2017.5)**: $\varpi=49.0585\pm0.0089\text{ mas}$, $\mu_{\alpha^*}=+99.023\pm0.005$, $\mu_\delta=-140.677\pm0.005\text{ mas/yr}$, transit RMS $=0.0507\text{ mas}$ (MLE transit jitter $0.0386\text{ mas}$ vs `agis_source_excess_noise` $0.0335\text{ mas}$, giving $\chi^2_\nu=1.25, p=0.105$). Neither 7-param acceleration ($\Delta\text{BIC}=+4.02$) nor a 1.1–5000 d 2D periodogram detects an orbit (near 635 d: $\Delta\chi^2=6.41$ for 4 dof, $p=0.17, \alpha_{\max}=0.031\text{ mas}$).
- **Mass limit**: **Gaia DR4 rules out any face-on heavy dark companion** (edge-on $\alpha_1\approx 0.020\text{ mas}$):
  - **Bayesian** (marginalized over Keplerian RV MCMC, $M_\star=0.60\pm0.05\,M_\odot$, isotropic $\cos i$, $\Omega$): **$m_c = 0.233^{+0.063}_{-0.040}\,M_{\rm Jup}$**, **$m_c < 0.357\,M_{\rm Jup}$ (95%)**, **$< 0.482\,M_{\rm Jup}$ (99.7%)**; **$i > 35.0^\circ$ (95%)**, **$> 24.3^\circ$ (99.7%)**; $\alpha_1 < 0.0337 / 0.0451\text{ mas}$; $P(m_c>1\,M_{\rm Jup})=8.3\times10^{-12}$.
  - **Profile-likelihood** (no $\cos i$ prior, transit-averaged): **$m_c < 0.49 / 0.62\,M_{\rm Jup}$** (95%/99.7%, $i>21.6^\circ$); per-CCD gives $<0.46/0.55\,M_{\rm Jup}$. A $1\,M_{\rm Jup}$ body is excluded at $6.1\text{–}7.5\sigma$, $13\,M_{\rm Jup}$ brown dwarf at $>100\sigma$, $80\,M_{\rm Jup}$ star at $>600\sigma$. An equal-mass luminous twin ($L_2\approx L_1$) would require $i\approx 0.05^\circ$ (chance $\sim 4\times10^{-7}$), and Gaia shows `multipeak=0/82`, `blended=0/82`, `ipd_error_al=0.073 mas`.

## 5. Strongest Counter-Argument & Untested Hypotheses

- **Strongest case against `REAL PLANET`**: An unusually coherent 1.74 yr Zeeman/magnetic cycle in an active M dwarf ($A_{\rm rot}\approx 5\text{ m/s}$), supported by three mild flags: (1) white-noise `S1-M2` vs `S1-K5` $3.35\sigma$ tension and `M2_post` RV–FWHM correlation ($r=-0.50$), (2) modest local 635 d GP power in `S1 halpha` ($p=0.008$) and `Comb FWHM` ($p=0.02$), and (3) a $+2.28\sigma$ independent-band redward slope in $K(\lambda)$ ($6.0\to 9.4\text{ m/s}$, though paired 446$-$652 nm is $-1.42\sigma$), qualitatively reminiscent of $\lambda^2$ Zeeman broadening. Yet sustaining 8.8 phase-locked cycles over 15.35 yr ($\lambda_{\rm cyc}\to\infty$, $dK/dt=+0.01\pm0.17\text{ m/s/yr}$) with no dominant 635 d peak in `CaHK`, `Halpha`, `dLW`, or `FWHM` strongly favors a $0.20\,M_{\rm Jup}$ planet.
- **Untested here**: (1) Near-IR RVs or Zeeman-insensitive line-by-line RVs; (2) contemporaneous 2008–2023 photometry; (3) S2 order chromaticity or overlapping S1/S2 epochs (41 d gap); (4) simultaneous multidimensional GP across RV + activity; (5) direct astrometric detection of the $\sim 20\,\mu\text{as}$ planetary wobble.
