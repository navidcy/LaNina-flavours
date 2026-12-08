#!/bin/bash
# Download the input data read by the Figure 5-7 notebooks (01a_analysis.ipynb and
# 02a_cholorophyll_plotting.ipynb):
#
#   NOAA/CIRES/DOE 20th Century Reanalysis V3 (20CRv3), monthly means, NOAA PSL
#       https://psl.noaa.gov/data/gridded/data.20thC_ReanV3.html
#   ESA Ocean Colour CCI v6.0 chlorophyll-a, obs4MIPs monthly 0.5° product, PML
#       https://climate.esa.int/en/projects/ocean-colour/
#   HadISST v1.1 SST, Met Office Hadley Centre
#       https://www.metoffice.gov.uk/hadobs/hadisst/
#
# The files are saved with the paths the notebooks expect, relative to DATA_DIR:
#
#   20CR/gph/hgt.mon.mean_500.nc          500 hPa geopotential height (extracted from hgt.mon.mean.nc)
#   20CR/precip/prate.mon.mean.nc         precipitation rate
#   20CR/slp/prmsl.mon.mean.nc            mean sea-level pressure
#   20CR/tas/air.2m.mon.mean.nc           2 m air temperature
#   20CR/wind/omega.mon.mean.nc           omega on pressure levels
#   20CR/wind/uwnd.mon.mean.nc            zonal wind on pressure levels
#   20CR/wind/uwnd.hgtAbvSfc.mon.mean.nc  zonal wind at heights above the surface
#   20CR/wind/vwnd.hgtAbvSfc.mon.mean.nc  meridional wind at heights above the surface
#   CHLOR-A_mon_obs4MIPS_SeaWiFS-MODIS-MERIS-VIIRS-OLCI_L3S_fv6.0_0.5deg_19970901-20220630.nc
#   HadISST_sst.nc
#
# Usage:  DATA_DIR=/path/to/dir OCCCI_FTP_USER=... OCCCI_FTP_PASSWORD=... ./download_data.sh
#         (default DATA_DIR: ./data next to this script; for OCCCI_FTP_* see the chlorophyll section)
#
# The notebooks read ./data, so either use the default or symlink DATA_DIR to Figure_5_6_7/data.
#
# Needs about 45 GB of free space (8 GB of it only while the 500 hPa level is extracted),
# and `ncks` and `ncwa` from NCO for that extraction (on Gadi: `module load nco`).
# Existing files are not downloaded again.

set -euo pipefail

DATA_DIR="${DATA_DIR:-$(cd "$(dirname "$0")" && pwd)/data}"
mkdir -p "$DATA_DIR"
cd "$DATA_DIR"

download() {   # download <url> <output file>
    local url="$1" out="$2"
    if [[ -s "$out" ]]; then
        echo "$out already exists, skipping"
        return
    fi
    mkdir -p "$(dirname "$out")"
    echo "Downloading $url"
    # resume partial downloads, and give up on a stalled transfer (< 1 kB/s for 60 s)
    # so that the next attempt picks it up again
    local attempt
    for attempt in 1 2 3 4 5 6 7 8 9 10; do
        if curl --fail --location --silent --show-error \
                --speed-limit 1000 --speed-time 60 \
                --continue-at - --output "$out.part" "$url"; then
            break
        fi
        if [[ $attempt == 10 ]]; then
            echo "giving up on $url" >&2
            return 1
        fi
        echo "attempt $attempt failed, retrying in 15 s" >&2
        sleep 15
    done
    mv "$out.part" "$out"
}

# 20CRv3 monthly means (the "MO" directories; the "SI-MO" ones hold the same files)
PSL=https://downloads.psl.noaa.gov/Datasets/20thC_ReanV3/Monthlies

download $PSL/sfcMO/prate.mon.mean.nc                   20CR/precip/prate.mon.mean.nc
download $PSL/miscMO/prmsl.mon.mean.nc                  20CR/slp/prmsl.mon.mean.nc
download $PSL/2mMO/air.2m.mon.mean.nc                   20CR/tas/air.2m.mon.mean.nc
download $PSL/prsMO/omega.mon.mean.nc                   20CR/wind/omega.mon.mean.nc
download $PSL/prsMO/uwnd.mon.mean.nc                    20CR/wind/uwnd.mon.mean.nc
download $PSL/hgt_above_sfcMO/uwnd.hgtAbvSfc.mon.mean.nc 20CR/wind/uwnd.hgtAbvSfc.mon.mean.nc
download $PSL/hgt_above_sfcMO/vwnd.hgtAbvSfc.mon.mean.nc 20CR/wind/vwnd.hgtAbvSfc.mon.mean.nc

# geopotential height: keep only the 500 hPa level (the full file is 8 GB)
GZ500=20CR/gph/hgt.mon.mean_500.nc
if [[ ! -s $GZ500 ]]; then
    download $PSL/prsMO/hgt.mon.mean.nc 20CR/gph/hgt.mon.mean.nc
    echo "Extracting the 500 hPa level into $GZ500"
    ncks -O -d level,500.0,500.0 20CR/gph/hgt.mon.mean.nc $GZ500.tmp
    ncwa -O -a level $GZ500.tmp $GZ500      # drop the length-1 level dimension
    rm $GZ500.tmp
    if [[ "${KEEP_FULL_HGT:-0}" != 1 ]]; then
        rm 20CR/gph/hgt.mon.mean.nc
    fi
fi

# ESA OC-CCI v6.0 chlorophyll-a, obs4MIPs format, 0.5°, from PML's FTP server. The server
# needs the public user name and password listed under "FTP" on the ESA Ocean Colour CCI data
# page (https://climate.esa.int/en/projects/ocean-colour/data/); pass them in OCCCI_FTP_USER
# and OCCCI_FTP_PASSWORD.
CHL=CHLOR-A_mon_obs4MIPS_SeaWiFS-MODIS-MERIS-VIIRS-OLCI_L3S_fv6.0_0.5deg_19970901-20220630.nc
if [[ ! -s "$CHL" ]]; then
    if [[ -z "${OCCCI_FTP_USER:-}" || -z "${OCCCI_FTP_PASSWORD:-}" ]]; then
        echo "Set OCCCI_FTP_USER and OCCCI_FTP_PASSWORD to download $CHL" >&2
        exit 1
    fi
    download "ftp://${OCCCI_FTP_USER}:${OCCCI_FTP_PASSWORD}@ftp.rsg.pml.ac.uk/occci-v6.0/obs4mips/$CHL" "$CHL"
fi

# HadISST, used for the La Niña classification in 01a_analysis.ipynb
download https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz HadISST_sst.nc.gz
if [[ ! -s HadISST_sst.nc ]]; then
    gunzip --keep HadISST_sst.nc.gz
fi

# record what was downloaded and when
{
    echo "Downloaded on $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    sha256sum 20CR/*/*.nc "$CHL" HadISST_sst.nc
} > DOWNLOADED.txt
cat DOWNLOADED.txt
