#!/usr/bin/env bash
set -euo pipefail

ROOT="${1:-/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2}"
BASE="${ROOT}/enm/climate/worldclim_2p5m"

download_one() {
  local url="$1" outdir="$2" outfile="$3"
  mkdir -p "${outdir}"
  if [[ -s "${outdir}/${outfile}" ]]; then
    echo "exists: ${outdir}/${outfile}"
  else
    echo "download: ${url}"
    curl -L --fail --retry 5 --retry-delay 10 -C - \
      -o "${outdir}/${outfile}" "${url}"
  fi
}

# WorldClim 1.4 is used throughout so paleo layers share the same baseline.
download_one \
  "https://geodata.ucdavis.edu/climate/worldclim/1_4/grid/cur/bio_2-5m_bil.zip" \
  "${BASE}/current" "bio_2-5m_bil.zip"

for spec in \
  "CCSM4 ccmidbi_2-5m.zip" \
  "MIROC-ESM mrmidbi_2-5m.zip" \
  "MPI-ESM-P memidbi_2-5m.zip"; do
  read -r model archive <<< "${spec}"
  download_one "https://geodata.ucdavis.edu/climate/cmip5/mid/${archive}" \
    "${BASE}/mh/${model}" "${archive}"
done

for spec in \
  "CCSM4 cclgmbi_2-5m.zip" \
  "MIROC-ESM mrlgmbi_2-5m.zip" \
  "MPI-ESM-P melgmbi_2-5m.zip"; do
  read -r model archive <<< "${spec}"
  download_one "https://geodata.ucdavis.edu/climate/cmip5/lgm/${archive}" \
    "${BASE}/lgm/${model}" "${archive}"
done

# WorldClim supplies one LIG BIO reconstruction at 30 arc-sec. It is resampled
# to the cropped 2.5-minute current template during preprocessing.
download_one \
  "https://geodata.ucdavis.edu/climate/worldclim/1_4/grid/pst/lig/lig_30s_bio.zip" \
  "${BASE}/lig" "lig_30s_bio.zip"

echo "WorldClim archives ready under ${BASE}"
