#!/bin/sh
# Download the witness of PR #692 (data only, no code) into a new directory and check its SHA-256:
# math-optimization-problems/c1a-sidon-autocorrelation @ 6e48666, upper-bound-exact/certificate/witness_c1a_N8388608.i64le.gz (20.6 MB).
# Usage: ./fetch.sh [CERTS_ROOT]   (default: ./certs)
set -e
here=$(cd "$(dirname "$0")" && pwd)
root=${1:-$here/certs}
mkdir -p "$root" && cd "$root"
if [ -d pr692 ] && [ -n "$(ls -A pr692)" ]; then echo "refusing: $root/pr692 is not empty"; exit 1; fi
mkdir -p pr692
curl -s -f -L -o pr692/witness_c1a_N8388608.i64le.gz \
  https://raw.githubusercontent.com/math-optimization-problems/c1a-sidon-autocorrelation/6e48666980fb0fd65c8fb5dd04ba21a119f833e5/upper-bound-exact/certificate/witness_c1a_N8388608.i64le.gz
shasum -a 256 -c "$here/SHA256SUMS"
