#!/bin/sh
# Download the witness of PR #709 (data only; verify.py of the PR is never fetched or run) and check its SHA-256:
# d3lefts/d3lefts @ 5e8f997, research/erdos-minimum-overlap/2026-12-11/construction.json (945 KB).
# Usage: ./fetch.sh [CERTS_ROOT]   (default: ./certs)
set -e
here=$(cd "$(dirname "$0")" && pwd); root=${1:-$here/certs}; mkdir -p "$root/pr709" && cd "$root"
curl -s -f -L -o pr709/construction.json \
  https://raw.githubusercontent.com/d3lefts/d3lefts/5e8f9971b0c38d433e019375ab58c914f4184f90/research/erdos-minimum-overlap/2026-12-11/construction.json
shasum -a 256 -c "$here/SHA256SUMS"
