# SW Cygni empirical replication

Author line: Aarush C, Independent Researcher.

## Reproduce
From the extracted archive root, with Python 3, NumPy, pandas, SciPy and Matplotlib installed:

```
python swcyg_empirical/analyze.py
python swcyg_empirical/models.py
python swcyg_empirical/sensitivity.py
```

The input files must be alongside the `swcyg_empirical` directory. `analyze.py` also accepts an optional input directory argument. The FITS parser is intentionally restricted to the scalar fields in the supplied SPOC files; the original FITS files are required locally. No Astropy is required. Model results use seeded NumPy Gaussian draws. Small numerical differences across library/BLAS versions are possible. `first.sha256` lists the eight principal outputs from the first run; `verification.txt` records the successful second-run hash comparison. Re-run `sha256sum -c first.sha256` in `swcyg_empirical` to check these exact versions. `make_paper.py` is the document assembly script; it requires python-docx and writes to the repository root; the supplied corrected Word document includes subsequent pagination fixes.

## Data provenance
- Historical: CDS VizieR J/AJ/107/1868, Berrington & Hall 1994, https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/107/1868 . Original ephemeris: https://adsabs.harvard.edu/pdf/1994AJ....107.1868B . User-supplied CSV export required locally; not included in the public bundle.
- Modern: NASA TESS SPOC TIC 185403173, sectors 14, 15, 41, 56, 75, 76 and 83, user-supplied MAST download. https://mast.stsci.edu/ . Original archive required locally; not included in the public bundle.
- The locally generated `historical_audit.csv` shows two inconsistent dates excluded from the primary analysis. `historical_clean.csv` groups duplicate cycles.
- `tess_minima.csv` contains the fitted centres in BJD_TDB, formal covariance errors and selection diagnostics. `paired.csv` contains the adjacent primary/secondary difference check.
- `model_results.csv`, `forecast.csv`, `diagnostic.csv`, `power.csv`, `false_positive.csv`, `smooth_transition.csv`, `harmonics.csv` are the results of the empirical analysis. Forecast comparison uses approximate mixed time standards; a free offset in the joint fit is NOT a physical conversion.
- `known_frequency_experiment` is the prior synthetic schedule experiment, NOT real data. Its original `run.py` uses the old absolute hinge fraction; use the new `diagnostic.csv` in the empirical directory for relative linear-residualised fractions. The prior false-positive figures in the paper were independently aggregated from the archived CSV.

The public repository supplies the code and selected outputs; independent author verification is still outstanding. The scripts and figures are supplied for independent review. The manuscript discusses uncertainty assumptions and remaining limitations.
