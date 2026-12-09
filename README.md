# LaNina-flavours

Study of the different flavours of La Nina and their impacts.

The analyses and notebooks reproduce the figures included in the manuscript:

> Freund, M. B., Heidemann, H., Sengupta, A., Lieber, R., and Constantinou, N. C. (2026). [Characteristics and impacts of La Niña diversity on Pacific teleconnections](https://www.navidconstantinou.com/publications/LaNina-flavours.pdf). _Climate Dynamics_ (submitted July 2026), [doi:10.21203/rs.3.rs-10585283/v1](https://doi.org/10.21203/rs.3.rs-10585283/v1).

### Team
[Mandy Freund](https://github.com/ClimateFreund), [Hanna Heidemann](https://github.com/h-hdm), [Aditya Sengupta](https://github.com/adisen99), [Ruby Lieber](https://scholar.google.com/citations?user=GII-JJIAAAAJ&hl=en), [Navid Constantinou](https://github.com/navidcy)

### Contents

- `Figure_1`: negative sea-surface temperature anomalies over the Pacific for 2020/21, 2021/22, and 2022/23.

- `Figure_2`: composites of SST anomalies during CP and EP La Niña events between 1900 and 2023 in the equatorial Pacific

- `Figure_3`: CP and EP La Niña composites of sea-surface temperature anomalies from HadISST (1900-2023)

- `Figure_4`: investigations from ACCESS-OM2-01 ocean--sea ice model forced with JRA55-do atmospheric reanalysis from 1958-2023

  To access the ocean model output you need to [join the NCI projects](https://my.nci.org.au/mancini): `xp65`, `ik11`, and `cj50`.

- `Figure_5_6_7`:
  * Seasonal composites of mean sea-level pressure
  * Seasonal evolution of rainfall anomaly composites
  * Seasonal climatology of chlorophyll-a concentration

  The input data (20CRv3 monthly fields, ESA CCI chlorophyll-a and HadISST) can be downloaded with `Figure_5_6_7/download_data.sh`; on NCI's Gadi, submit `Figure_5_6_7/download_data.pbs` to the `copyq` queue.

- `Table_A1`: classification of La Niña events (CP, EP, Mixed) from an EOF analysis of HadISST, ERSST and COBE SSTs, with scripts to download the data
