#!/bin/sh
# Download the two data files of PR #680 (data only, no code) into a new directory and check their SHA-256:
# AndreRoehrig/optimization-constants-certificates @ 812a0aa, certificates/c49.json (the 459-product base), and
# zpsparks2026/optimizationproblems @ 299d5c0, research-artifacts/falsifai-c49/delta.json (31 removals, 30 additions).
# Usage: ./fetch.sh [CERTS_ROOT]   (default: ./certs)
set -e
here=$(cd "$(dirname "$0")" && pwd)
root=${1:-$here/certs}
mkdir -p "$root" && cd "$root"
if [ -d pr680 ] && [ -n "$(ls -A pr680)" ]; then echo "refusing: $root/pr680 is not empty"; exit 1; fi
mkdir -p pr680
curl -s -f -L -o pr680/base-c49.json \
  https://raw.githubusercontent.com/AndreRoehrig/optimization-constants-certificates/812a0aa62e5ca32d6c3d09efa98045dca0bc6489/certificates/c49.json
curl -s -f -L -o pr680/delta.json \
  https://raw.githubusercontent.com/zpsparks2026/optimizationproblems/299d5c0aa9937e8c3c4b5fce71db942a59e25c5f/research-artifacts/falsifai-c49/delta.json
shasum -a 256 -c "$here/SHA256SUMS"
