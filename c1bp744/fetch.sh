#!/bin/sh
# Download the witness of PR #744 (data only; the archive's verify.py and Lean files are never run) and check it:
# Zenodo 10.5281/zenodo.25130509, erdos36-6848-20261212-v7.zip (206,437 bytes, MD5 dc3734e3bbe9dc4a63619b5a90d5c4d4 as stated in the PR).
# Usage: ./fetch.sh [CERTS_ROOT]   (default: ./certs)
set -e
here=$(cd "$(dirname "$0")" && pwd); root=${1:-$here/certs}; mkdir -p "$root/pr744" && cd "$root"
tmp=$(mktemp -d); curl -s -f -L -o "$tmp/v7.zip" "https://zenodo.org/records/25130509/files/erdos36-6848-20261212-v7.zip?download=1"
[ "$(md5 -q "$tmp/v7.zip" 2>/dev/null || md5sum "$tmp/v7.zip" | cut -d' ' -f1)" = dc3734e3bbe9dc4a63619b5a90d5c4d4 ]
unzip -o -q -j "$tmp/v7.zip" witness.json -d pr744; shasum -a 256 -c "$here/SHA256SUMS"
