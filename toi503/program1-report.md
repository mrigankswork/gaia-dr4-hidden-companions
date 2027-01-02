# Report of program 1 (GPT-6.3 Astra)

Its text is unchanged below. Log names refer to its own working files, which are not all in this folder.

---

TOI-503 b HOLDS for prograde motion with projected angle **λ = +0.8° ± 3.8°**. The measured angle is consistent with zero. This does not establish a three-dimensional tilt, a nonzero misalignment or synchronized rotation.

## What was measured

On 10 February 2025, 46 public Keck/KPF exposures include 25 outside the transit. The brown dwarf hides successively different parts of the rotating star. Its moving deficit of stellar absorption, measured relative to the star outside transit, crosses from the approaching to the receding side. I used a grazing chord averaged over the companion disk and seven samples per exposure. In the convention of model.py the shadow centre is A x + B y, and λ is atan2(−B,A).

I checked the stored fits and refitted the profiles with zero503.py. The primary fit uses a comparison spectrum of HD 109358, 44 valid orders, a free correction to the orbital amplitude, a velocity offset and a fitted local profile. Starting prograde, stationary or retrograde converged to the same result. Along and across the chord I get +21.97 and −0.295 km/s. The width is 6.08 km/s. These local shadow speeds need not equal a disk-wide rotation measurement.

The prewritten PLAN-BD test passes for motion. The along-chord speed exceeds seven times even the largest primary time-block jackknife error of 2.76 km/s. The photon error is 1.72 km/s. An independently specified prograde-minus-reverse track score was 8.51 times its outside-transit noise, with no ties or exceedances in 30,000 time shuffles (plus-one estimate 0.000033). Two disjoint green ranges gave 6.22 and 7.43 times that noise, and the red orders 3.69. The red-only speed of 36.4 km/s is noisy, with a time-block jackknife error up to 17.2 km/s. I would not infer a separate red angle. The 4460–6860 Å windows exclude major atmospheric bands and use a further atmospheric mask. The split bands and alternative template are checks on one night, not independent transits.

## Total error and limitations

The velocity origin matters because the transit grazes one limb. The out-of-transit profile centre from symmetry is 2.051 km/s above the adopted 27 km/s reference. Its order bootstrap scatter is 0.154 km/s. The second comparison star, HD 127334, gives 2.213. Green subranges give 1.338 and 2.462, and red gives 2.460. The first and second templates have different line patterns. The absolute systemic speed from the [discovery study](https://doi.org/10.3847/1538-3881/ab7245) alone cannot fix the local photospheric line centre. I adopted a conservative **1 km/s** uncertainty in the origin, comparable to the full variation between bands. This choice is a systematic allowance. It is not a measured standard deviation. A shared shift of the stellar and shadow profiles cancels. The uncertainty of interest is their relative offset.

| Contribution | Degrees |
|---|---:|
| Relative zero, 1 km/s times measured sensitivity | 2.77 |
| Largest order or time jackknife spread across both templates | 2.24 |
| Largest fibre or baseline change from primary | 1.36 |
| Transit geometry and timing from photometry | 0.21 |
| Profile and drift model change | 0.21 |
| Comparison star change | 0.19 |

I added these in quadrature in total503.py. The result is an approximate uncertainty budget. Some contributions overlap. The largest jackknife already covers the photon angle error of 0.73° and primary three- and six-frame bootstrap scatters of 0.91° and 0.88°. I did not add those again. Line shifts that vary from centre to limb and stellar surface flows are not separately measured. They could bias a grazing chord.

The seven-sector TESS fit gives mid-transit BJD 2460716.853521, within 0.77 minute of the [published ephemeris](https://arxiv.org/abs/2505.21270) propagated 605 cycles. Moving the centre by a minute changed λ by 0.51°. Changing the linear limb coefficient by 0.15 and testing instantaneous versus 300-second exposures changed it by under 0.03°. The three fibres gave +0.89°, −0.18° and +2.13°. A pre-transit-only baseline gave −0.18° and a post-transit baseline +1.00°. Changing the orbital sine to a line or quadratic gave +0.77° or +0.68°. Allowing a velocity and profile-width change per frame gave +0.56°. The etalon drift scatter was 1.48 m/s and applying it changed the angle by 0.02°. See bdfinal.log, bdnuis.log, bdstats.log, photons.log, cal503.log and zero503.log.

## Earlier work and rotation

I found no earlier published projected angle under TOI-503, TOI-503b or TIC 186812530 in searches for Rossiter–McLaughlin, Doppler tomography, obliquity and spin–orbit measurements. [TEPCat](https://www.astro.keele.ac.uk/jkt/tepcat/planets/TOI-503.html) explicitly lists no obliquity entry on its dated system page. The [discovery study](https://doi.org/10.3847/1538-3881/ab7245) discusses rotation and tides. [Wong et al.](https://doi.org/10.3847/1538-3881/ababad) measured the phase curve. Neither supplies this angle. Catalogues lag and I cannot establish priority.

The separate SYNC.md test fails to reject synchronization. The first Fourier zero gives about 26.2 km/s, with approximately 0.25 km/s order scatter and a 25.1–27.4 km/s range from limb darkening alone. Synchronous speeds at the two adopted radii are 23.39 ± 0.69 and 24.35 ± 0.55 km/s. The required five-error discrepancy at both radii is absent. After masking eclipses and fitting orbital harmonics, no common independent 2.5–5 day period persists across seasons and detrending choices in TESS. See sync.log. The true stellar inclination remains unknown.
