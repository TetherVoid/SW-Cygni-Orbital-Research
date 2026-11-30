# Are Abrupt Orbital Period Changes Identifiable in SW Cygni?

**Aarush C — Independent Researcher**

Research draft and computational replication materials. Not peer reviewed or accepted for publication.

The study compares smooth orbital timing models and structural breaks using historical SW Cygni eclipse timings and TESS light curves. It tests detectability using simulated period jumps on real historical epochs. Statistical break detection does not prove a physically abrupt change.

## Reproduce

Use Python 3 and install the requirements:

```sh
python -m pip install -r requirements.txt
python swcyg_empirical/analyze.py
python swcyg_empirical/models.py
python swcyg_empirical/sensitivity.py
```

The original input files must be placed in the repository root as `SW_Cyg_table_0.csv` and `SW_Cyg_TESS.zip`. These inputs and the manuscript are not included in this initial code deposit. Obtain the original catalogue and SPOC light curves from the archives below. The FITS archive should contain the seven original light-curve FITS files.

## Data provenance

- Historical: Berrington & Hall (1994), [CDS VizieR J/AJ/107/1868](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/107/1868); [original paper](https://adsabs.harvard.edu/pdf/1994AJ....107.1868B).
- Modern: [NASA MAST](https://mast.stsci.edu/), TESS SPOC, TIC 185403173, sectors 14, 15, 41, 56, 75, 76 and 83.

## Scientific limitations

Historical measurement uncertainties are partly assumed; full HJD-to-BJD conversion is outstanding; the historical-to-modern observation gap remains; independent validation of eclipse extraction and a comprehensive novelty search are necessary. The analysis and manuscript were developed with AI assistance. Independent reproduction and author verification are still required. No new licence is asserted for the manuscript, code or third-party data. Source data retain their original terms.

This initial deposit includes core scripts; the full manuscript, reference outputs and additional materials have yet to be uploaded.
