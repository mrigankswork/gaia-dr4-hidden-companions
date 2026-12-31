# TESS checks of 27 Gaia binaries

## What I measured

I retrieved all 302 target-sector combinations returned by TESScut. I rejected cutouts without a usable star, removed flagged cadences, subtracted the outer-pixel median and summed pixels within 1.65 pixels. The CSV lists the sectors actually fitted. Times are TESScut TIME in days relative to JD 2457000. I did not independently recompute the barycentric correction.

I searched close to the Gaia and candidate periods, then fitted repeating trapezoids to locally detrended data. For three long-period systems I seeded the fit at a visible or catalogued dip to avoid artifacts. Epoch is the displayed dip, which can be the secondary. Errors combine fit covariance, event scatter and timing floors of about one minute at epoch and 0.001 day across the baseline. For TIC 373674579 I combined the periods from both eclipses. The two broad waves have descriptive trough fits only.

No odd-even difference reached four sigma. I found no persuasive reason to halve or double a Gaia period. The other-dip columns report four-sigma candidates from a phase scan, predicted conjunction and half-cycle test. These are local significances, vulnerable to variability and multiple trials. Blank means no qualifying detection. For TIC 268320188 and 234496405, local quadratic fits recover deeper dips than the running median used for the plot.

I fitted a Gaussian to each sector’s eclipse difference image after removing local quadratic trends. Offsets are median east and north in arcseconds, with a two-arcsecond systematic floor. The neighbour table includes Gaia DR4 sources within 42 arcseconds capable of the depth minus one error at twice the target throughput. Dilution uses RP flux ratios (G fallback) and a Gaussian aperture model of width 0.75 pixel. Colours, missing sources and crowding limit this correction. Confirmation means the target is favoured at TESS resolution.

## What I infer

Masses and radii use solar units. M2_edge is the supplied Gaia orbit mass at 90 degrees. The bounds vary velocity and host mass together and allow grazing at conjunction using the larger of the radius proxy and the numerical mass in solar units for companion size. These are sensitivity ranges, not confidence intervals. Both-velocity systems lack supplied mass errors.

For inferior conjunction only, the TIC radius times the square root of corrected fractional depth estimates companion radius. Errors include TIC uncertainty (20% assumed where missing), depth scatter, 10% radius systematics and half the estimated contaminating light as uncertainty. Grazing, limb darkening and luminous companions can bias results beyond these errors. Superior eclipses measure hidden light, so I leave radius blank. Density bounds combine opposite mass and radius extremes.

I compared the low-mass proxies with [the empirical binary relation](https://api-digital.inta.es/api/core/bitstreams/1a4e8f70-6c3e-45fa-8905-77bcd3e71ffe/content#page=5), R = 0.0282 + 0.935 M, allowing 0.02 solar radii scatter. None securely demonstrates inflation.

## Follow-up priorities

1. TIC 268320188 has the lowest mass, about 0.105, and a 3.46-solar-radius host. An independent host radius would greatly improve its density.
2. TIC 96966437 offers a flat eclipse and a 0.125-solar-mass companion with a measured host-radius error. It is a promising mass-radius test.
3. TIC 234496405 pairs a 0.134-solar-mass companion with an evolved host on an eccentric 22.4-day orbit. It could constrain tidal evolution.

TIC 349904891 merits a tidal light-curve model. TIC 26493474 shows a smooth double wave with no convincing narrow residual after fitting six harmonics. Neither merits an eclipse claim from these data.
