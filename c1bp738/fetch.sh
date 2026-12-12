#!/bin/sh
# Download the witness of PR #738 (data only; the PR's verify.py and C checker are never fetched or run) and check its SHA-256:
# SonnyChecksIn/GoCheckYourself-Releases @ d4e153f, collections/erdos36-upper-reclaim-v2/construction.json (400 KB).
# Usage: ./fetch.sh [CERTS_ROOT]   (default: ./certs)
set -e
here=$(cd "$(dirname "$0")" && pwd); root=${1:-$here/certs}; mkdir -p "$root/pr738" && cd "$root"
curl -s -f -L -o pr738/construction.json \
  https://raw.githubusercontent.com/SonnyChecksIn/GoCheckYourself-Releases/d4e153ffb10415de6bde88a9e03e5656d22bace9/collections/erdos36-upper-reclaim-v2/construction.json
shasum -a 256 -c "$here/SHA256SUMS"
