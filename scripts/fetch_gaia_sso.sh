#!/usr/bin/env bash
set -euo pipefail

OUT_DIR="${1:-raw_gaia_dr3}"
BASE_URL="https://cdn.gea.esac.esa.int/Gaia/gdr3/Solar_system/sso_reflectance_spectrum"

mkdir -p "$OUT_DIR"
echo "Downloading ESA Gaia DR3 sso_reflectance_spectrum shards into $OUT_DIR ..."

curl -fsSL "$BASE_URL/_MD5SUM.txt" -o "$OUT_DIR/_MD5SUM.txt"
for i in $(seq -w 0 19); do
  fname="SsoReflectanceSpectrum_${i}.csv.gz"
  if [ ! -f "$OUT_DIR/$fname" ]; then
    echo "  fetching $fname"
    curl -fsSL "$BASE_URL/$fname" -o "$OUT_DIR/$fname"
  fi
done

echo "Verifying MD5 checksums..."
(
  cd "$OUT_DIR"
  if command -v md5sum >/dev/null 2>&1; then
    md5sum -c _MD5SUM.txt
  else
    while read -r expected fname; do
      [ -z "$expected" ] && continue
      actual=$(md5 -q "$fname")
      if [ "$actual" != "$expected" ]; then
        echo "MISMATCH: $fname ($actual != $expected)" >&2
        exit 1
      fi
    done < _MD5SUM.txt
    echo "All 20 shards verified OK."
  fi
)
