# Table A1: classification of La Niña events from observed SST

Reproduces Table A1 of the paper: La Niña events (1900–2023) classified as Central Pacific (CP), Eastern Pacific (EP)
or Mixed, from an EOF analysis of tropical Pacific SST in three observational datasets.

| file | what it does |
|---|---|
| `download_obs_sst.sh` | downloads HadISST v1.1, ERSST v5 and COBE-SST2 (about 1.5 GB) into `data/` (or `$DATA_DIR`) |
| `download_obs_sst.pbs` | runs the download on Gadi's `copyq` (the queue with internet access): `qsub -v DATA_DIR=/path download_obs_sst.pbs` |
| `la_nina_classification.py` | the classification: seasonal anomalies, quadratic detrending, EOFs, event identification, CP/EP type, 2-of-3 consensus |
| `classify-LaNina-obs.ipynb` | applies it to the three datasets and compares the result with Table A1 |

The notebook reads the data from `data/`, or from the directory in the environment variable `LANINA_OBS_DIR`.

## Results

Output of `classify-LaNina-obs.ipynb` (climatology and quadratic trend over 1900–2023; PC2 averaged over the
qualifying seasons), also saved in `la_nina_classification_obs_1900-2023.csv`.

**Reproduced classification (two-of-three consensus)**

- **CP:** 1908, 1909, 1910, 1916, 1917, 1920, 1924, 1933, 1938, 1942, 1949, 1950, 1954, 1955, 1964, 1970, 1971, 1973, 1974, 1975, 1984, 1988, 1998, 1999, 2000, 2007, 2010, 2011, 2020, 2022
- **EP:** 1906, 1915, 1922, 1962, 1967, 1995, 2017, 2021
- **Mixed:** 1903

**Comparison with Table A1**

- Every CP and EP event in Table A1 is found, and 29 of the 30 have the same type. The exception is 1903, which is Mixed here and CP in Table A1.
- For 1958–2023, the period of the ACCESS-OM2 analysis (Figure 4), every CP and EP year matches Table A1. The one difference is 1995, which all three datasets classify as EP but Table A1 lists as Mixed.
- None of Table A1's 7 Mixed years (1908, 1910, 1916, 1917, 1922, 1949, 1995) comes out as Mixed here, because at least two datasets agree on each one's type. The rule used for "Mixed" in the paper therefore seems to be stricter than "no two datasets agree".
- The reproduction finds three early events that Table A1 doesn't list as CP or EP: 1915 (EP), 1917 (CP; Mixed in Table A1) and 1920 (CP).

**Per-dataset classification** (– means no La Niña in that dataset; ≠ marks a difference from Table A1)

| year | HadISST | ERSST | COBE | reproduced | Table A1 | |
|---|---|---|---|---|---|---|
| 1903 | EP | CP | – | Mixed | CP | ≠ |
| 1906 | EP | EP | – | EP | EP |  |
| 1908 | CP | EP | CP | CP | Mixed | ≠ |
| 1909 | CP | CP | CP | CP | CP |  |
| 1910 | CP | CP | CP | CP | Mixed | ≠ |
| 1915 | EP | EP | CP | EP | – | ≠ |
| 1916 | CP | CP | CP | CP | Mixed | ≠ |
| 1917 | – | CP | CP | CP | Mixed | ≠ |
| 1920 | – | CP | CP | CP | – | ≠ |
| 1922 | EP | EP | EP | EP | Mixed | ≠ |
| 1924 | CP | CP | CP | CP | CP |  |
| 1933 | CP | CP | CP | CP | CP |  |
| 1938 | CP | CP | CP | CP | CP |  |
| 1942 | CP | EP | CP | CP | CP |  |
| 1949 | CP | CP | EP | CP | Mixed | ≠ |
| 1950 | CP | CP | CP | CP | CP |  |
| 1954 | CP | CP | CP | CP | CP |  |
| 1955 | CP | CP | CP | CP | CP |  |
| 1962 | EP | EP | EP | EP | EP |  |
| 1964 | CP | CP | CP | CP | CP |  |
| 1967 | EP | EP | EP | EP | EP |  |
| 1970 | CP | CP | CP | CP | CP |  |
| 1971 | CP | CP | CP | CP | CP |  |
| 1973 | CP | CP | CP | CP | CP |  |
| 1974 | CP | CP | CP | CP | CP |  |
| 1975 | CP | CP | CP | CP | CP |  |
| 1984 | CP | CP | CP | CP | CP |  |
| 1988 | CP | CP | CP | CP | CP |  |
| 1995 | EP | EP | EP | EP | Mixed | ≠ |
| 1998 | CP | CP | CP | CP | CP |  |
| 1999 | CP | CP | CP | CP | CP |  |
| 2000 | CP | CP | CP | CP | CP |  |
| 2007 | CP | CP | CP | CP | CP |  |
| 2010 | CP | CP | CP | CP | CP |  |
| 2011 | CP | CP | CP | CP | CP |  |
| 2017 | EP | EP | EP | EP | EP |  |
| 2020 | CP | CP | CP | CP | CP |  |
| 2021 | CP | EP | EP | EP | EP |  |
| 2022 | CP | CP | CP | CP | CP |  |
