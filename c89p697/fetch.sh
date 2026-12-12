#!/bin/sh
# Download the certificate of PR #697 (data only, no code): math-optimization-problems/c89a-ramsey-multiplicity-constant
# @ 7a90379, upper-bound-exact/certificate/cert_c89a_k4_ub.json.gz, into a new directory and check its SHA-256.
# Usage: ./fetch.sh [CERTS_ROOT]   (default: ./certs)
set -e
here=$(cd "$(dirname "$0")" && pwd)
root=${1:-$here/certs}
mkdir -p "$root" && cd "$root"
if [ -d pr697 ] && [ -n "$(ls -A pr697)" ]; then echo "refusing: $root/pr697 is not empty"; exit 1; fi
mkdir -p pr697
curl -s -f -L -o pr697/cert_c89a_k4_ub.json.gz \
  https://raw.githubusercontent.com/math-optimization-problems/c89a-ramsey-multiplicity-constant/7a90379e6ccdb4b74fc9b5367e3d151960dbc837/upper-bound-exact/certificate/cert_c89a_k4_ub.json.gz
shasum -a 256 -c "$here/SHA256SUMS"
