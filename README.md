# Are Abrupt Orbital Period Changes Identifiable in SW Cygni?

**Aarush C — Independent Researcher**

[Read the corrected manuscript (Word)](SW_Cygni_Empirical_Research_Paper_Fixed.docx).

Research draft and computational replication materials. This work has not been peer reviewed or accepted for publication. The manuscript and analysis were developed with AI assistance; independent author verification and astronomical validation remain outstanding.

## Repository contents

- [Empirical analysis](swcyg_empirical/): historical catalogue processing, TESS eclipse extraction, structural-break tests, unknown-frequency bootstrap, model forecasts, derived results, four figures, and checksums.
- [Earlier known-frequency experiment](swcyg_empirical/known_frequency_experiment/): synthetic observing schedules, not stellar observations. Includes the original simulation script and reference hashes; detailed synthetic outputs can be regenerated.
- [Detailed replication instructions](swcyg_empirical/README.md).

## Reproduce

Use Python 3. From the repository root:

```sh
python -m pip install -r requirements.txt
python swcyg_empirical/analyze.py
python swcyg_empirical/models.py
python swcyg_empirical/sensitivity.py
python swcyg_empirical/verify_outputs.py
```

Before running, obtain the original data from the cited archives and place the following files in the repository root:

| Local input | Source |
| --- | --- |
| `SW_Cyg_table_0.csv` | [CDS VizieR J/AJ/107/1868](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/107/1868), Berrington & Hall (1994), [original paper](https://adsabs.harvard.edu/pdf/1994AJ....107.1868B) |
| `SW_Cyg_TESS.zip` | [NASA MAST](https://mast.stsci.edu/), TESS SPOC, TIC 185403173, sectors 14, 15, 41, 56, 75, 76 and 83; ZIP containing the original light-curve FITS files |

Verify the input provenance and match the original catalogue export and photometry products before interpreting any output. The raw inputs and historical audit/cleaned timing tables are not redistributed here pending rights verification. The analysis regenerates the historical tables locally. The repository is not a self-contained data archive.

For the earlier simulation (does not require astronomy data):

```sh
python swcyg_empirical/known_frequency_experiment/run.py
```

The script regenerates its results, epochs, diagnostics and figures in its own directory.

## Reproducibility and scientific limitations

The previous computational run recorded matching SHA-256 hashes for eight principal outputs on a second execution. The supplied verification script checks these against the archived manifest after regeneration. This is not an independent validation of the method. Different NumPy/SciPy/BLAS versions can produce numerical or byte-level differences. The optional document assembly script writes an earlier layout; the corrected manuscript is supplied separately.

Historical timing uncertainties are partly assumed. HJD-to-BJD conversion is not fully resolved, the gap between historical and TESS observations remains, and independent eclipse-fitting validation and a comprehensive novelty search are necessary. Statistical evidence for a breakpoint does not prove an abrupt physical orbital change.

The original datasets retain their source terms. No new licence is asserted for the manuscript, code or third-party data.
