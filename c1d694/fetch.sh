#!/bin/sh
# Download the witness of PR #694 (data only, no code) into a new directory and check its SHA-256:
# math-optimization-problems/c1d-signed-autocorrelation @ c86fb57, upper-bound-exact/certificate/witness_c1d_N13107200.i64le.gz (90.7 MB).
# Usage: ./fetch.sh [CERTS_ROOT]   (default: ./certs)
set -e
here=$(cd "$(dirname "$0")" && pwd)
root=${1:-$here/certs}
mkdir -p "$root" && cd "$root"
if [ -d pr694 ] && [ -n "$(ls -A pr694)" ]; then echo "refusing: $root/pr694 is not empty"; exit 1; fi
mkdir -p pr694
curl -s -f -L -o pr694/witness_c1d_N13107200.i64le.gz \
  https://raw.githubusercontent.com/math-optimization-problems/c1d-signed-autocorrelation/c86fb579e9d1d8cbc23da5520a7fedff5c702fb4/upper-bound-exact/certificate/witness_c1d_N13107200.i64le.gz
shasum -a 256 -c "$here/SHA256SUMS"
