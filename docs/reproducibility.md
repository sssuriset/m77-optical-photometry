# Reproducibility notes

## Data lineage

1. Four calibrated Skynet PROMPT-2 observations were supplied for the project, two in B and two in R. The individual frames are retained for reference. The FITS headers contain exposure and observation metadata. The individual B frames do not include celestial WCS solutions; no independent restacking or WCS fitting is claimed.
2. Afterglow aligned, averaged and (where needed) cropped the exposures. The two supplied stacks are the inputs to the Python analysis. They have `COMBMETH=AVERAGE`, `SUMEXP=293.34` s (B) and 220 s (R), and `EXPTIME=146.67` s (B) and 110 s (R).
3. The six-point CSV is the original photometry export supplied with the coursework. Its fluxes, magnitudes and uncertainties are the source of reported rates, colors and SNR. The photometry was not performed by the plotting code.
4. The original notebook is preserved without changing its source or saved outputs. The local reproduction uses the same equations, celestial locations, image stretches, and stellar fit cutouts. It saves a diagnostic table rather than only displaying the aperture comparison.

The report records a manually selected gain of 1 electron/ADU for Afterglow. The FITS stacks report different gain metadata (2.39147 and 2.37042). The local script carries through the reported uncertainties and does not recalculate detector noise with these header gains.

## Flux comparison

The diagnostic calculates a fixed, pixel-center circular aperture of radius five pixels and median sky annulus of radii 10–15 pixels. The center is obtained directly by WCS-transforming each listed celestial coordinate. No fractional-pixel weighting, background clipping, centroid iteration, or aperture correction is used.

The differences are substantial, for example:

| Band | Point | Exported net flux (ADU) | Nominal check (ADU) |
|---|---|---:|---:|
| B | C1 | 23855.08 | 11977.51 |
| B | C2 | 47707.90 | 25497.12 |
| R | C1 | 37087.80 | 42625.49 |
| R | C2 | 71220.31 | 51543.76 |

Replacing the median sky with its mean changes the result but does not consistently improve agreement. A simple local intensity-weighted recentering was explored separately; it did not reconcile the measurements either. No new settings were tuned to force a match, and no independent aperture flux replaces a measurement in the paper.

The discrepancy could arise from a difference in centering, fractional pixel weights, background estimation, input image state, or other photometry settings. It cannot be attributed to a single cause using the exported table and images alone. To resolve it, obtain the saved Afterglow photometry settings/session or rerun the photometry in Afterglow on the exact stacked images, retaining per-band aperture centers, pixel masks/weights, settings and background estimates.

## Observational uncertainties

The original flux and magnitude uncertainties are not recalculated here. All twelve exported magnitudes agree with the exposure-normalized flux formula (zero point 20) to within 0.0005 mag, consistent with the precision of the export. The color uncertainty assumes independent random errors. It does not include differences in PSF, photometric zero points, correlated noise introduced by registration, or background modeling.

## Before public release

The original report credits a collaborative observation and measurement effort. Confirm permission to redistribute the FITS inputs and photometry export before committing these data or making the repository public. Review the notebook outputs, derived figures/tables and PDF for the same release decision. The local archive includes all input data for private reproducibility; FITS and the input CSV are ignored by Git by default. No license is assigned to the collaborative data or paper.
