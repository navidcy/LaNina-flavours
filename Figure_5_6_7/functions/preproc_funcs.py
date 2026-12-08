"""Pre-processing and statistics helpers used by the Figure 5-7 notebooks.

The functions are grouped as:

* detrending
* anomaly calculation
* correlation / regression between two fields
* significance tests (Mann-Whitney U, Mann-Kendall trend)

Most "field" functions wrap a 1-D helper with ``xr.apply_ufunc`` so that the
1-D operation is applied at every grid point along the dimension ``dim``.
"""

import numpy as np
import pymannkendall as mk
import xarray as xr
from scipy import stats
from statsmodels.tsa.seasonal import STL


# ---------------------------------------------------------------------------
# Detrending
# ---------------------------------------------------------------------------

def detrend1d_check(arr, period):
    """Remove the STL (seasonal-trend decomposition) trend from a 1-D series."""
    res = STL(arr, period=period).fit()
    return arr - res.trend


def detrend_separate_check(da, dim, period):
    """Apply ``detrend1d_check`` at every point of ``da`` along ``dim``."""
    return xr.apply_ufunc(
        detrend1d_check,
        da,
        input_core_dims=[[dim]],
        output_core_dims=[[dim]],
        kwargs=dict(period=period),
        vectorize=True,
        dask="parallelized",
    )


def detrend_dim(da, dim, deg=1):
    """Remove a polynomial fit of degree ``deg`` along ``dim``."""
    p = da.polyfit(dim=dim, deg=deg)
    fit = xr.polyval(da.coords[dim], p.polyfit_coefficients)
    return da - fit


def detrend_rolling_window(da, window_size=15):
    """Remove a centred running mean of ``window_size`` time steps.

    The series is padded at both ends with its edge values so that the running
    mean is defined for every time step; the padding is cut off again before
    the running mean is subtracted.
    """
    pad_size = window_size // 2
    padded_data = da.pad(time=(pad_size, pad_size), mode="edge")
    smoothed_data = (
        padded_data.rolling(time=window_size, center=True)
        .mean("time")
        .isel(time=slice(pad_size, -pad_size))
    )
    return da - smoothed_data


# ---------------------------------------------------------------------------
# Anomalies
# ---------------------------------------------------------------------------

def calc_anom(input_da, base_clim):
    """Monthly anomalies of ``input_da`` relative to the monthly climatology of ``base_clim``."""
    da_clim = base_clim.groupby("time.month").mean("time")
    return input_da.groupby("time.month") - da_clim


def calc_anom_annual(input_da, base_clim):
    """Anomalies of ``input_da`` relative to the time mean of ``base_clim``."""
    da_clim = base_clim.mean("time")
    return input_da - da_clim


# ---------------------------------------------------------------------------
# Correlation and regression
# ---------------------------------------------------------------------------

def get_corr_1d(x, y):
    """Spearman rank correlation coefficient of two 1-D series."""
    statistic, _ = stats.spearmanr(x, y)
    return statistic


def get_regr_1d(x, y):
    """Slope of the least-squares linear regression of ``y`` on ``x``."""
    res = stats.linregress(x, y)
    return res.slope


def get_pval_1d(x, y):
    """p-value of the Spearman rank correlation of two 1-D series."""
    _, pval = stats.spearmanr(x, y)
    return pval


def get_corr(x, y, dim):
    """Spearman correlation between ``x`` and ``y`` along ``dim`` at every point."""
    return xr.apply_ufunc(
        get_corr_1d, x, y, input_core_dims=[[dim], [dim]], vectorize=True, dask="parallelized"
    )


def get_regr(x, y, dim):
    """Linear-regression slope of ``y`` on ``x`` along ``dim`` at every point."""
    return xr.apply_ufunc(
        get_regr_1d, x, y, input_core_dims=[[dim], [dim]], vectorize=True, dask="parallelized"
    )


def get_pval(x, y, dim):
    """Spearman-correlation p-value between ``x`` and ``y`` along ``dim`` at every point."""
    return xr.apply_ufunc(
        get_pval_1d, x, y, input_core_dims=[[dim], [dim]], vectorize=True, dask="parallelized"
    )


# ---------------------------------------------------------------------------
# Significance tests
# ---------------------------------------------------------------------------

def mannwhitneyu1d(dist1, dist2):
    """p-value of the Mann-Whitney U test between two 1-D samples."""
    return float(stats.mannwhitneyu(dist1, dist2).pvalue)


def mannwhitneyu3d(da1, da2, dim):
    """Mann-Whitney U p-value at every point, comparing ``da1`` and ``da2`` along ``dim``.

    The two samples may have different lengths along ``dim``.
    """
    return xr.apply_ufunc(
        mannwhitneyu1d,
        da1,
        da2,
        input_core_dims=[[dim], [dim]],
        exclude_dims={dim},
        vectorize=True,
        dask="parallelized",
    )


def calc_trend1d(x: np.ndarray):
    """Sen's slope from the Hamed-Rao modified Mann-Kendall test, times 10.

    The factor of 10 turns a per-time-step slope into a per-10-time-steps one
    (per decade for annual data). Returns NaN for series that sum to zero
    (e.g. all-zero land points).
    """
    if np.nansum(x) != 0:
        res = mk.hamed_rao_modification_test(x)
        return res.slope * 10
    return np.nan


def calc_trend_pval1d(x: np.ndarray):
    """p-value of the Hamed-Rao modified Mann-Kendall trend test (NaN if the series sums to zero)."""
    if np.nansum(x) != 0:
        res = mk.hamed_rao_modification_test(x)
        return res.p
    return np.nan


def _check_dataarray(da):
    if not isinstance(da, xr.DataArray):
        raise TypeError("'xr.DataArray' input is required, not the %s" % (type(da)))


def calc_trend3d(da: xr.DataArray, dim: str):
    """``calc_trend1d`` at every point of ``da`` along ``dim``."""
    _check_dataarray(da)
    return xr.apply_ufunc(
        calc_trend1d, da, input_core_dims=[[dim]], vectorize=True, dask="parallelized"
    )


def calc_trend_pval3d(da: xr.DataArray, dim: str):
    """``calc_trend_pval1d`` at every point of ``da`` along ``dim``."""
    _check_dataarray(da)
    return xr.apply_ufunc(
        calc_trend_pval1d, da, input_core_dims=[[dim]], vectorize=True, dask="parallelized"
    )
