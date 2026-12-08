"""EOF-based identification and CP/EP classification of La Niña events.

Implements the method in the paper's Methods ("ENSO classification") and Appendix A:

* EOF analysis of seasonally averaged tropical Pacific SST (15°S–15°N, 140°E–80°W);
* before the EOF analysis the seasonal climatology over the full record is removed and the
  record is quadratically detrended;
* a La Niña occurs when PC1 falls below −0.5 standard deviations for at least two consecutive
  seasons;
* the event is Central Pacific (CP) when PC2 < 0 and Eastern Pacific (EP) when PC2 ≥ 0;
* an event enters Table A1 as CP or EP when at least two of HadISST, ERSST and COBE agree on
  its occurrence and type, and as 'Mixed' when the datasets do not agree on the type.

Details that the paper does not spell out follow Freund et al. (2024, Environ. Res. Lett. 19,
114005) where it is explicit, and are otherwise the usual choices:

* seasons are the non-overlapping DJF, MAM, JJA and SON; incomplete seasons are dropped;
* the two consecutive seasons must include the peak season DJF (Freund et al. 2024), so year Y is a
  La Niña year when PC1 < −0.5 in DJF (Dec Y – Feb Y+1) and in SON Y or MAM Y+1; Y is the start year;
* PC2 is averaged over the qualifying seasons;
* grid points are weighted by sqrt(cos(latitude)); the PCs are standardised to unit variance;
* EOF1 is positive in Niño3.4, so La Niña has PC1 < 0; EOF2 is negative in Niño1+2, so PC2 > 0
  adds cooling in the far eastern Pacific (an EP event).
"""

import numpy as np
import pandas as pd
import xarray as xr

REGION = {"lat": (-15, 15), "lon": (140, 280)}   # 15°S–15°N, 140°E–80°W, longitudes in 0–360
SEASON_OF_MONTH = {12: "DJF", 3: "MAM", 6: "JJA", 9: "SON"}


# ---------------------------------------------------------------------------
# Loading the observational datasets
# ---------------------------------------------------------------------------

def _standardise(sst, lat_name, lon_name):
    """Rename to lat/lon, longitudes to 0–360, both ascending, and cut out REGION."""
    sst = sst.rename({lat_name: "lat", lon_name: "lon"})
    sst = sst.assign_coords(lon=sst.lon % 360).sortby("lon").sortby("lat")
    return sst.sel(lat=slice(*REGION["lat"]), lon=slice(*REGION["lon"]))


def load_hadisst(path):
    """HadISST v1.1 (1°). Sea-ice/missing values (−1000) are masked."""
    sst = xr.open_dataset(path)["sst"]
    sst = sst.where(sst > -100)
    return _standardise(sst, "latitude", "longitude")


def load_ersst(path):
    """ERSST v5 (2°) from NOAA PSL."""
    return _standardise(xr.open_dataset(path)["sst"], "lat", "lon")


def load_cobe(path):
    """COBE-SST2 (1°) from NOAA PSL."""
    return _standardise(xr.open_dataset(path)["sst"], "lat", "lon")


# ---------------------------------------------------------------------------
# Seasonal anomalies and EOFs
# ---------------------------------------------------------------------------

def seasonal_means(sst):
    """Non-overlapping DJF/MAM/JJA/SON means of monthly `sst`; incomplete seasons are dropped.

    Seasons are labelled by the calendar year of their first month, so DJF Y = Dec Y – Feb Y+1.
    """
    means = sst.resample(time="QS-DEC").mean("time")
    nmonths = sst.time.resample(time="QS-DEC").count()
    means = means.where(nmonths == 3, drop=True)
    season = [SEASON_OF_MONTH[m] for m in means.time.dt.month.values]
    return means.assign_coords(season=("time", season), year=("time", means.time.dt.year.values))


def anomalies_quadratic_detrended(seas):
    """Remove the seasonal climatology of the whole record, then a quadratic trend at each grid point."""
    anom = seas.groupby("season") - seas.groupby("season").mean("time")
    values = anom.transpose("time", "lat", "lon").values.reshape(anom.sizes["time"], -1)
    valid = np.isfinite(values).all(axis=0)
    t = np.arange(anom.sizes["time"], dtype=float)
    coeffs = np.polyfit(t, values[:, valid], deg=2)
    detrended = np.full_like(values, np.nan)
    detrended[:, valid] = values[:, valid] - np.vander(t, 3) @ coeffs
    return anom.transpose("time", "lat", "lon").copy(data=detrended.reshape(anom.transpose("time", "lat", "lon").shape))


def box_mean(field, lat, lon):
    return float(field.sel(lat=slice(*lat), lon=slice(*lon)).mean(["lat", "lon"]))


def eof_analysis(anom, neofs=2):
    """EOFs of `anom` (time, lat, lon) with sqrt(cos(lat)) weighting, via SVD.

    Returns standardised PCs, EOF patterns (regression of the anomalies on the standardised PCs,
    in the units of `anom` per standard deviation) and the fraction of variance explained.
    Grid points with any missing value are left out.
    """
    valid = np.isfinite(anom).all("time")
    stacked = anom.where(valid).stack(point=("lat", "lon")).dropna("point")
    data = stacked.transpose("time", "point").values
    w = np.sqrt(np.cos(np.deg2rad(stacked.lat.values)))
    U, S, _ = np.linalg.svd(data * w, full_matrices=False)
    explained = S ** 2 / np.sum(S ** 2)

    pcs, eofs = [], []
    for k in range(neofs):
        pc = U[:, k] / U[:, k].std()
        pcs.append(xr.DataArray(pc, dims="time", coords={"time": anom.time}))
        reg = (data * pc[:, None]).mean(axis=0)
        eofs.append(xr.DataArray(reg, dims="point", coords={"point": stacked.point})
                    .unstack("point").reindex_like(anom.isel(time=0, drop=True)))
    pcs = xr.concat(pcs, dim="mode").assign_coords(mode=np.arange(1, neofs + 1))
    eofs = xr.concat(eofs, dim="mode").assign_coords(mode=np.arange(1, neofs + 1))

    # sign conventions: EOF1 > 0 in Niño3.4, EOF2 < 0 in Niño1+2 (PC2 > 0 means EP)
    if box_mean(eofs.sel(mode=1), (-5, 5), (190, 240)) < 0:
        eofs[0], pcs[0] = -eofs[0], -pcs[0]
    if box_mean(eofs.sel(mode=2), (-10, 0), (270, 280)) > 0:
        eofs[1], pcs[1] = -eofs[1], -pcs[1]
    return pcs, eofs, explained[:neofs]


# ---------------------------------------------------------------------------
# Events
# ---------------------------------------------------------------------------

def la_nina_years(pcs, threshold=-0.5):
    """La Niña years from standardised PCs (with `season` and `year` coordinates on time).

    Year Y is a La Niña year when PC1 < threshold in DJF Y and in SON Y or MAM Y+1. The type is
    CP when PC2, averaged over the qualifying seasons, is negative and EP otherwise; the type from
    PC2 in DJF alone is also given.
    """
    df = pd.DataFrame({"year": pcs.year.values, "season": pcs.season.values,
                       "PC1": pcs.sel(mode=1).values, "PC2": pcs.sel(mode=2).values})
    df = df.set_index(["year", "season"])
    rows = []
    for (year, season), r in df.iterrows():
        if season != "DJF" or r.PC1 >= threshold:
            continue
        neighbours = [(year, "SON"), (year + 1, "MAM")]
        qualifying = [(year, "DJF")] + [k for k in neighbours
                                        if k in df.index and df.loc[k, "PC1"] < threshold]
        if len(qualifying) < 2:
            continue
        pc2_mean = df.loc[qualifying, "PC2"].mean()
        rows.append({"year": year,
                     "seasons": ", ".join(f"{s} {y}" for y, s in qualifying),
                     "PC1 DJF": r.PC1, "PC2 mean": pc2_mean, "PC2 DJF": r.PC2,
                     "type": "EP" if pc2_mean >= 0 else "CP",
                     "type (PC2 DJF)": "EP" if r.PC2 >= 0 else "CP"})
    return pd.DataFrame(rows).set_index("year")


def classify(sst, start=None, end=None):
    """Full classification of monthly `sst` (lat/lon in 0–360, cut to REGION).

    Returns (pcs, eofs, explained, years). The climatology and the quadratic trend are computed
    over [start, end] (default: the whole record), which is the paper's "full length of the record".
    """
    sst = sst.sel(time=slice(start, end))
    seas = seasonal_means(sst).load()
    anom = anomalies_quadratic_detrended(seas)
    pcs, eofs, explained = eof_analysis(anom)
    pcs = pcs.assign_coords(season=anom.season, year=anom.year)
    return pcs, eofs, explained, la_nina_years(pcs)


def consensus(years_by_dataset, column="type"):
    """Combine per-dataset classifications as in Appendix A.

    A year is CP (EP) when at least two datasets classify it as CP (EP). It is 'Mixed' when at least
    two datasets find a La Niña but no type has two votes. Years found by only one dataset are dropped.
    """
    table = pd.DataFrame({name: years[column] for name, years in years_by_dataset.items()})
    rows = []
    for year, r in table.sort_index().iterrows():
        votes = r.dropna()
        if len(votes) < 2:
            continue
        counts = votes.value_counts()
        if counts.get("CP", 0) >= 2:
            kind = "CP"
        elif counts.get("EP", 0) >= 2:
            kind = "EP"
        else:
            kind = "Mixed"
        rows.append({"year": year, **r.to_dict(), "consensus": kind})
    return pd.DataFrame(rows).set_index("year")


def compare_with_table(result, table, start=None, end=None):
    """Compare a {kind: years} result with a {kind: years} reference, both as dicts of lists."""
    rows = []
    for kind in ["CP", "EP", "Mixed"]:
        ours = {y for y in result.get(kind, []) if (start is None or start <= y <= end)}
        ref = {y for y in table.get(kind, []) if (start is None or start <= y <= end)}
        rows.append({"type": kind, "Table A1": len(ref), "reproduced": len(ours), "in both": len(ours & ref),
                     "only reproduced": sorted(ours - ref), "only Table A1": sorted(ref - ours)})
    return pd.DataFrame(rows).set_index("type")


# Table A1 of the paper (start years of La Niña events, 1900–2023)
TABLE_A1 = {
    "CP": [1903, 1909, 1924, 1933, 1938, 1942, 1950, 1954, 1955, 1964, 1970, 1971, 1973,
           1974, 1975, 1984, 1988, 1998, 1999, 2000, 2007, 2010, 2011, 2020, 2022],
    "EP": [1906, 1962, 1967, 2017, 2021],
    "Mixed": [1908, 1910, 1916, 1917, 1922, 1949, 1995],
}
