# Empirical replication

Aarush C — Independent Researcher.

Run all commands from the repository root:

```sh
python -m pip install -r requirements.txt
python swcyg_empirical/analyze.py
python swcyg_empirical/models.py
python swcyg_empirical/sensitivity.py
python swcyg_empirical/verify_outputs.py
```

The first script requires `SW_Cyg_table_0.csv` and `SW_Cyg_TESS.zip` at the repository root, or in a directory supplied as its optional argument. See the [root README](../README.md) for provenance. The restricted FITS parser is designed for the supplied SPOC files; no Astropy is required. The historical audit and grouped catalogue are regenerated locally and are not tracked. Do not interpret the approximate mixed time standards as a completed physical conversion.

The model and sensitivity scripts read their inputs and write results in this directory. `first.sha256` is the archived eight-file reference manifest and `verification.txt` is the prior run's verification record. The cross-platform checker reports missing or mismatching outputs; numerical-library differences can affect hashes. The historical cleaned table must be generated first.

## Files

- `tess_minima.csv`: fitted centres, formal errors and acceptance diagnostics.
- `tess_sectors.csv`, `paired.csv`: primary-sector summaries and adjacent primary/secondary differences.
- `model_results.csv`, `forecast.csv`, `diagnostic.csv`, `power.csv`, `false_positive.csv`, `smooth_transition.csv`, `harmonics.csv`: empirical and simulation results.
- `tess_phase.png`, `oc_forecast.png`, `identifiability.png`, `power.png`: scientific figures.
- `run.log`: archived computation log.
- `make_paper.py`: optional manuscript assembly script; run from the root using `python swcyg_empirical/make_paper.py`. It writes the earlier layout to the root, not the corrected Word document.
- `known_frequency_experiment/run.py`: earlier synthetic experiment with fixed known frequency. Its original diagnostic uses the absolute hinge fraction, not the relative linear-residualised fraction used in the empirical analysis. Run it separately to regenerate detailed CSVs and figures. Reference hashes are provided.

This deposit is a research draft, not independent scientific verification. The original astronomical input files and historical derived timing tables are withheld pending redistribution checks.
