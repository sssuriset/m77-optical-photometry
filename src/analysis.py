"""Reproduce the numerical analysis from the Methods and Instrumentation report.

The Afterglow export is the source of reported photometry. The nominal pixel
aperture is an independent diagnostic, not a replacement for those fluxes.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[1]
BANDS = ("B", "R")
STAR_PIXELS = {"B": [(79, 704), (734, 886), (630, 206)],
               "R": [(78, 705), (733, 888), (629, 207)]}
CENTER = SkyCoord("02:42:40.7", "-00:00:47.7", unit=(u.hourangle, u.deg))


def load_stacks(folder):
    """Load one average stack per filter, checking image and exposure metadata."""
    images, headers = {}, {}
    for path in sorted(folder.glob("*.fits")):
        with fits.open(path) as hdul:
            h = hdul[0].header.copy()
            band = h["FILTER"].strip().upper()
            if band not in BANDS:
                continue
            if band in images:
                raise ValueError(f"Multiple stacks for filter {band}")
            if h.get("COMBMETH", "").upper() != "AVERAGE":
                raise ValueError(f"{path.name}: expected a mean stack")
            if not np.isfinite(h["EXPTIME"]) or h["EXPTIME"] <= 0:
                raise ValueError(f"{path.name}: invalid effective exposure")
            images[band] = hdul[0].data.astype(float)
            headers[band] = h
    if set(images) != set(BANDS):
        raise ValueError("Provide an averaged B and R FITS stack.")
    return images, headers


def photometry_results(table, headers):
    """Exposure-normalize Afterglow fluxes and propagate reported errors."""
    df = table.copy()
    for band in BANDS:
        t = float(headers[band]["EXPTIME"])
        if (df[f"{band}_flux_err"] <= 0).any():
            raise ValueError(f"Nonpositive {band} flux uncertainty")
        df[f"{band}_rate"] = df[f"{band}_flux"] / t
        df[f"{band}_rate_err"] = df[f"{band}_flux_err"] / t
        df[f"{band}_SNR"] = df[f"{band}_flux"] / df[f"{band}_flux_err"]
    df["B_minus_R"] = df["B_mag"] - df["R_mag"]
    df["color_err"] = np.hypot(df["B_mag_err"], df["R_mag_err"])
    df["color_reliable"] = (df["B_SNR"] >= 5) & (df["R_SNR"] >= 5)
    return df


def aperture_flux(data, x, y, radius=5, inner=10, outer=15, background="median"):
    """Unweighted pixel-center aperture with a local annular background."""
    if not 0 < radius < inner < outer:
        raise ValueError("Expected aperture radius < inner annulus < outer annulus")
    h, w = data.shape
    x0, x1 = max(0, int(np.floor(x - outer))), min(w, int(np.ceil(x + outer)) + 1)
    y0, y1 = max(0, int(np.floor(y - outer))), min(h, int(np.ceil(y + outer)) + 1)
    Y, X = np.mgrid[y0:y1, x0:x1]
    r2 = (X - x)**2 + (Y - y)**2
    pixels = data[y0:y1, x0:x1]
    ap = pixels[(r2 <= radius**2) & np.isfinite(pixels)]
    sky = pixels[(r2 >= inner**2) & (r2 <= outer**2) & np.isfinite(pixels)]
    if not ap.size or not sky.size:
        raise ValueError("Empty aperture or background annulus")
    sky_level = np.median(sky) if background == "median" else np.mean(sky)
    return float(np.sum(ap - sky_level)), len(ap), float(sky_level)


def aperture_check(images, headers, df):
    """Compare the original nominal aperture check against the group export."""
    coords = SkyCoord(df["RA"].tolist(), df["DEC"].tolist(), unit=(u.hourangle, u.deg))
    rows = []
    for band in BANDS:
        x, y = WCS(headers[band]).celestial.world_to_pixel(coords)
        for i, (px, py) in enumerate(zip(x, y)):
            flux, n, sky = aperture_flux(images[band], px, py)
            mean_flux, _, _ = aperture_flux(images[band], px, py, background="mean")
            group_flux = df[f"{band}_flux"].iloc[i]
            rows.append({"point": df["point"].iloc[i], "band": band, "x_pixel": px,
                         "y_pixel": py, "aperture_pixels": n, "background_median_adu": sky,
                         "reported_flux_adu": group_flux, "nominal_flux_adu": flux,
                         "mean_background_flux_adu": mean_flux,
                         "nominal_minus_reported_adu": flux - group_flux})
    return pd.DataFrame(rows)


def gaussian(grid, bg, amplitude, x0, y0, sx, sy):
    x, y = grid
    return (bg + amplitude * np.exp(-0.5 * ((x-x0)**2/sx**2 + (y-y0)**2/sy**2))).ravel()


def stellar_fwhm(images, headers):
    """Fit the three stellar cutouts used in the submitted report."""
    rows = []
    for band in BANDS:
        scale = np.mean(proj_plane_pixel_scales(WCS(headers[band]).celestial)) * 3600
        for index, (x, y) in enumerate(STAR_PIXELS[band], 1):
            cutout = images[band][y-8:y+9, x-8:x+9]
            Y, X = np.indices(cutout.shape)
            bg = np.median(cutout)
            params, _ = curve_fit(gaussian, (X, Y), cutout.ravel(),
                                  p0=[bg, cutout.max()-bg, 8, 8, 2, 2],
                                  bounds=([-np.inf, 0, 5, 5, .3, .3],
                                          [np.inf, np.inf, 11, 11, 8, 8]))
            fwhm = 2*np.sqrt(2*np.log(2))*params[4:6]*scale
            rows.append([band, index, *fwhm, np.mean(fwhm)])
    return pd.DataFrame(rows, columns=["band", "star", "FWHM_x_arcsec",
                                       "FWHM_y_arcsec", "mean_arcsec"])


def save_figures(images, headers, df, output):
    coords = SkyCoord(df["RA"].tolist(), df["DEC"].tolist(), unit=(u.hourangle, u.deg))
    for marked, name in [(False, "m77_images.png"), (True, "m77_locations.png")]:
        fig, axes = plt.subplots(1, 2, figsize=(9, 4.5))
        for ax, band in zip(axes, BANDS):
            data = images[band]
            wcs = WCS(headers[band]).celestial
            x0, y0 = map(float, wcs.world_to_pixel(CENTER))
            x, y = wcs.world_to_pixel(coords)
            ix, iy = round(x0), round(y0)
            bg = np.nanmedian(data)
            peak = np.nanmax(data[iy-12:iy+13, ix-12:ix+13]) - bg
            scale = max(.04*peak, 1)
            ax.imshow(np.arcsinh((data-bg)/scale), origin="lower", cmap="gray",
                      vmin=0, vmax=np.arcsinh(peak/scale))
            ax.set(xlim=(x0-125, x0+125), ylim=(y0-125, y0+125),
                   title=f"{band} band", xlabel="x (pixels)", ylabel="y (pixels)")
            if marked:
                for px, py, label in zip(x, y, df["point"]):
                    ax.add_patch(Circle((px, py), 5, fill=False, edgecolor="white", linewidth=.9))
                    ax.text(px+7, py+4, label, color="white", fontsize=8)
        fig.tight_layout()
        fig.savefig(output/name, dpi=220, bbox_inches="tight")
        plt.close(fig)
    x = np.arange(len(df))
    fig, ax = plt.subplots(figsize=(7, 4))
    for band, shift, marker, color in [("B", -.1, "o", "tab:blue"), ("R", .1, "s", "tab:red")]:
        ax.errorbar(x+shift, df[f"{band}_rate"], yerr=df[f"{band}_rate_err"],
                    fmt=marker, capsize=3, label=band, color=color)
    ax.set_yscale("symlog", linthresh=5)
    ax.set_xticks(x, df["point"])
    ax.set(xlabel="Measurement location", ylabel="Local net flux rate (ADU/s)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output/"flux.png", dpi=220)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(7, 4))
    good = df["color_reliable"]
    for mask, label, face in [(good, "SNR ≥ 5 in both filters", "black"),
                              (~good, "Low SNR", "white")]:
        ax.errorbar(x[mask], df.loc[mask, "B_minus_R"], yerr=df.loc[mask, "color_err"],
                    fmt="o", color="black", markerfacecolor=face, capsize=3, label=label)
    ax.set_xticks(x, df["point"])
    ax.set(xlabel="Measurement location", ylabel="Instrumental B−R (mag)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output/"color.png", dpi=220)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.scatter(x-.1, df["B_SNR"], label="B", color="tab:blue")
    ax.scatter(x+.1, df["R_SNR"], label="R", color="tab:red", marker="s")
    ax.axhline(5, color="black", linestyle="--", label="SNR = 5")
    ax.set_yscale("log")
    ax.set_xticks(x, df["point"])
    ax.set(xlabel="Measurement location", ylabel="Signal-to-noise ratio")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output/"snr.png", dpi=220)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stacks", type=Path, default=ROOT/"data/stacks")
    parser.add_argument("--photometry", type=Path, default=ROOT/"data/photometry.csv")
    parser.add_argument("--output", type=Path, default=ROOT/"results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    images, headers = load_stacks(args.stacks)
    df = photometry_results(pd.read_csv(args.photometry), headers)
    df.to_csv(args.output/"results.csv", index=False)
    aperture_check(images, headers, df).to_csv(args.output/"aperture_check.csv", index=False)
    widths = stellar_fwhm(images, headers)
    widths.to_csv(args.output/"stellar_fwhm.csv", index=False)
    save_figures(images, headers, df, args.output)
    print(df[["point", "B_rate", "R_rate", "B_minus_R", "color_err",
              "B_SNR", "R_SNR", "color_reliable"]].round(3).to_string(index=False))
    print("\nMean FWHM (arcsec):\n", widths.groupby("band")["mean_arcsec"].mean())
    print("\nOutputs:", args.output)


if __name__ == "__main__":
    main()
