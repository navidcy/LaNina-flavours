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
