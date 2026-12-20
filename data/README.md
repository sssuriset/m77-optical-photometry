# Input files

The full private working copy includes:

- `stacks/M77_KIS_2_14567397_B_000_stack.fits`
- `stacks/M77_KIS_2_14567397_R_000_stack.fits`
- `photometry.csv`: original six-region Afterglow export.
- `observations/M77_B_000.fits`, `M77_B_001.fits`, `M77_R_002.fits`, `M77_R_003.fits`: original calibrated Skynet frames, renamed for readability. These are archival inputs, not used directly by the Python script.

The stack files and CSV are required to rerun `src/analysis.py`. The individual exposures are not. FITS data and the input photometry table are ignored by Git until redistribution permission is confirmed. See the observation log and checksums in `manifest.csv`.
