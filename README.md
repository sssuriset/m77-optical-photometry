# Optical Brightness and Color Across Messier 77 (NGC 1068)

This was my final project for Methods and Instrumentation at Florida Institute of Technology (Fall 2026). We observed Messier 77 through two optical filters to investigate differences in brightness and color between the circumnuclear region, spiral arms, and outer disk.

The project put several topics from the course into practice: CCD calibration, astrometry, point-spread functions, aperture photometry, signal-to-noise ratios, and the propagation of measurement uncertainty.

[Read the original course paper (PDF)](paper/Surisetti_M77_Optical_Brightness_and_Color.pdf) · [Original Colab notebook](notebooks/m77_original_colab.ipynb) · [Open in Google Colab](https://colab.research.google.com/drive/1vtBv5_aldGIf31gO_yABtSJN8fswsAyj?usp=sharing)

![Selected photometric locations on the two mean-stacked images of Messier 77](results/m77_locations.png)

*B- and R-filter stacks. An inverse hyperbolic sine stretch makes faint structures visible; the stretched pixels were not used for quantitative photometry.*

## Observations

We used the PROMPT-2 telescope at Cerro Tololo Inter-American Observatory through the Skynet Robotic Telescope Network. Two CCD exposures were obtained in each filter. Skynet provided calibrated frames, which we aligned and averaged using Afterglow.

| Filter | Individual exposure (s) | Number of exposures | Total exposure (s) | Mean-stacked image dimensions (pixels) |
|---|---:|---:|---:|---|
| B | 146.67 | 2 | 293.34 | 841 × 957 |
| R | 110.00 | 2 | 220.00 | 1055 × 1027 |

The effective exposure in the FITS headers is the individual exposure time; the images were **averaged**, not summed. The pixel scale is approximately 0.593 arcsec/pixel in both stacks.

## Physical and computational method

### CCD calibration and stacking

A detector records more than the incident astronomical signal. If $I_{raw}$ is the raw pixel value, $I_{bias}$ the electronic offset, $D$ the exposure-scaled, bias-corrected dark signal, and $I_{flat,norm}$ the normalized flat field, the calibrated image is

$$
I_{cal} = \frac{I_{raw}-I_{bias}-D}{I_{flat,norm}}.
$$

Skynet performed these corrections. They are described here to establish the physical meaning of the inputs, not as a claim that the Python code implements raw CCD calibration.

The World Coordinate System (WCS) maps a pixel location into right ascension and declination. Afterglow registered the exposures and calculated WCS solutions for the stacks. Both filters contain different pixel grids, so the Python code maps the same celestial coordinates into each image independently.

For two registered, equally exposed frames, the arithmetic mean is

$$
I_{stack}(x,y) = \frac{I_1(x,y)+I_2(x,y)}{2}.
$$

If each exposure has signal $S$ and independent noise with standard deviation $\sigma$, the mean retains $S$ and has noise $\sigma/\sqrt{2}$. The ideal improvement in signal-to-noise ratio is therefore a factor of $\sqrt{2}$. This prediction assumes comparable exposures and independent random noise.

### Aperture photometry

We sampled six locations: two circumnuclear positions (C1, C2), two spiral-arm positions (S1, S2), and two outer-disk positions (O1, O2). We avoided the active nucleus itself.

The reported measurements were obtained using Afterglow. In the report, the aperture radius was five pixels and the background annulus extended from 10 to 15 pixels. The aperture diameter is approximately 5.93 arcsec, or about 400 pc at an assumed distance of 14 Mpc.

Let $C_i$ be the value in aperture pixel $i$, $N$ the effective aperture area in pixels, and $\bar C_{bg}$ the estimated local background per pixel. The net aperture signal is

$$
F=\sum_{i=1}^{N} C_i-N\bar C_{bg}.
$$

This subtraction measures local contrast relative to the surrounding background. On an extended galaxy, the annulus can contain genuine galactic light.

The flux rate $f$ is obtained by dividing $F$ by the effective exposure time $t_{exp}$:

$$
f=\frac{F}{t_{exp}}.
$$

Instrumental magnitude is related logarithmically to flux rate:

$$
m=-2.5\log_{10}(f)+ZP,
$$

where $ZP$ is the instrumental zero point (20 in our Afterglow measurements). For distinct filters, B–R can be expressed as

$$
B-R=m_B-m_R=-2.5\log_{10}\left(\frac{f_B}{f_R}\right)+(ZP_B-ZP_R).
$$

A smaller color index means more blue signal relative to red signal within this instrumental system. No standard-star calibration was performed, so the reported values are instrumental colors rather than calibrated standard-system colors.

### Signal-to-noise and uncertainty

The signal-to-noise ratio compares net aperture flux $F$ with its reported uncertainty $\sigma_F$:

$$
\mathrm{SNR}=\frac{F}{\sigma_F}.
$$

For independent random magnitude errors in the two bands, subtraction of the magnitudes gives

$$
\sigma_{B-R}=\sqrt{\sigma_B^2+\sigma_R^2}.
$$

We used SNR ≥ 5 in **both** filters as a screening criterion for interpreting the color measurements. This is a project-specific criterion, not a guarantee that systematic errors are negligible.

### Image resolution

A point source appears extended in an astronomical image as a result of the optical system, atmospheric seeing, detector sampling, and other effects. We fitted a two-dimensional Gaussian to three stellar cutouts in each stack:

$$
I(x,y)=I_0+A\exp\left[-\frac{1}{2}\left(\frac{(x-x_0)^2}{\sigma_x^2}+\frac{(y-y_0)^2}{\sigma_y^2}\right)\right].
$$

Here $I_0$ is the local background, $A$ the stellar amplitude, $(x_0,y_0)$ the fitted center, and $\sigma_x$, $\sigma_y$ the widths along the two axes.

At half maximum, $\exp[-x^2/(2\sigma^2)]=1/2$. Solving for the half-width and doubling it yields

$$
\mathrm{FWHM}=2\sqrt{2\ln 2}\,\sigma.
$$

The fitted widths were converted from pixels to arcseconds using the FITS WCS. The width averaged over the three stars was 3.393 arcsec in B and 2.850 arcsec in R. The B image has a broader effective point-spread function by about 19%.

## Results

| Location | B flux rate (ADU/s) | R flux rate (ADU/s) | Instrumental B−R (mag) | B SNR | R SNR | Meets criterion |
|---|---:|---:|---:|---:|---:|---|
| C1 | 162.645 | 337.162 | 0.792 ± 0.030 | 50.03 | 48.64 | Yes |
| C2 | 325.274 | 647.457 | 0.747 ± 0.016 | 96.27 | 93.14 | Yes |
| S1 | 34.480 | 76.263 | 0.862 ± 0.106 | 13.32 | 14.88 | Yes |
| S2 | 17.206 | 8.342 | −0.786 ± 0.547 | 6.62 | 1.61 | No |
| O1 | 4.524 | 4.795 | 0.063 ± 0.940 | 1.74 | 0.92 | No |
| O2 | 3.855 | 2.652 | −0.406 ± 1.274 | 1.53 | 0.53 | No |

![Exposure-normalized photometric measurements](results/flux.png)

![Instrumental B−R measurements with one-sigma propagated measurement uncertainties](results/color.png)

Only C1, C2 and S1 meet the signal-to-noise criterion in both filters. Their instrumental colors are consistent within the reported uncertainties. C2 is much brighter than C1, but the measured color difference is only 0.045 mag with a combined random uncertainty of about 0.035 mag. The measurements do not establish a systematic color or stellar-age trend across M77.

## Reproducibility and limitations

The original Python notebook consumed stacked images and a table of Afterglow measurements. The new local script reproduces the derived quantities and figures without Colab's file uploader.

A separate nominal five-pixel aperture calculation in the notebook and local script does not reproduce all of the exported fluxes. The simple implementation uses pixel-center inclusion, fixed celestial coordinates, and a median annular background. The exact effective centering, pixel weights, background calculation, and other settings used for each original measurement have not been independently established. The reported results use the original Afterglow export; the [aperture comparison](results/aperture_check.csv) records the unresolved differences. See [reproducibility notes](docs/reproducibility.md).

Other limitations include unequal point-spread functions, possible extinction and gas-emission contributions, uncertain local sky subtraction in an extended object, uncalibrated magnitude zero points, and sparse spatial sampling. Two filter measurements alone cannot determine an individual region's stellar age.

## Run the analysis

With Python 3.12 and the supplied stacked FITS files and photometry table in `data/`:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python src/analysis.py
python -m unittest discover -s tests -v
```

The default workflow writes the results into `results/`. Input paths can be overridden with `--stacks` and `--photometry`; use `--output` to run without overwriting the included outputs.

| Path | Contents |
|---|---|
| `paper/` | PDF of the original submitted course paper |
| `notebooks/` | Original Google Colab notebook, preserved with its outputs |
| `src/analysis.py` | Local reproduction of the Python analysis |
| `data/` | Observational inputs and Afterglow export (see data notes) |
| `results/` | Regenerated tables and figures |
| `tests/` | Numerical and reproduction checks |
| `docs/reproducibility.md` | Sources, analysis boundary and aperture discrepancy |

## Acknowledgments

Course report by Sumanasri Surisetti. Observations and photometric measurements were obtained collaboratively with Kara Hender and Isabelle Lassiter. We acknowledge the Skynet Robotic Telescope Network and Afterglow Access for acquiring and reducing the observations.

The PDF is an undergraduate course report, not a peer-reviewed publication. The original notebook is retained as a record of the work submitted for the course; the local script and documentation were prepared with AI assistance as a subsequent portfolio revision. Scientific references appear in the paper.
