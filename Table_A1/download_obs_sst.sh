#!/bin/bash
# Download the three observational SST datasets used for the La Niña classification
# (Methods, "ENSO classification", and Appendix A of the paper):
#
#   HadISST v1.1   Met Office Hadley Centre   https://www.metoffice.gov.uk/hadobs/hadisst/
#   ERSST v5       NOAA PSL                   https://psl.noaa.gov/data/gridded/data.noaa.ersst.v5.html
#   COBE-SST2      NOAA PSL                   https://psl.noaa.gov/data/gridded/data.cobe2.html
#
# Usage:  DATA_DIR=/path/to/dir ./download_obs_sst.sh      (default DATA_DIR: ./data next to this script)
#
# The files are about 1.5 GB in total. Existing files are not downloaded again.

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

download https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz HadISST_sst.nc.gz
if [[ ! -s HadISST_sst.nc ]]; then
    gunzip --keep HadISST_sst.nc.gz
fi

download https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc ERSSTv5_sst.mnmean.nc
download https://downloads.psl.noaa.gov/Datasets/COBE2/sst.mon.mean.nc COBE2_sst.mon.mean.nc

# record what was downloaded and when
{
    echo "Downloaded on $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    sha256sum HadISST_sst.nc ERSSTv5_sst.mnmean.nc COBE2_sst.mon.mean.nc
} > DOWNLOADED.txt
cat DOWNLOADED.txt
