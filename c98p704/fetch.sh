#!/bin/sh
# Download the data of PR #704 (no code): ThomasPrellberg/no-three-in-line-wavefront-certificate @ 4484667,
# baseline/h.in (40x40 density), baseline/t.in (41x41 clock correction), baseline/certificate.txt (per-cell logs).
# Usage: ./fetch.sh [CERTS_ROOT]   (default: ./certs)
set -e
here=$(cd "$(dirname "$0")" && pwd)
root=${1:-$here/certs}
mkdir -p "$root/pr704" && cd "$root/pr704"
base=https://raw.githubusercontent.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/4484667001fc1735b639f91b60df1b3fec708551/baseline
for f in h.in t.in certificate.txt; do curl -s -f -L -o "$f" "$base/$f"; done
shasum -a 256 -c "$here/SHA256SUMS"
