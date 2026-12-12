#!/bin/sh
# Download verify_r2.py of PR #708 (aliuyar1234/verified-math-bounds @ 9b09145, 176-no-three-in-line) as DATA: it is
# never executed here; extract.py reads its two literal tables with ast.literal_eval. Usage: ./fetch.sh [CERTS_ROOT]
set -e
here=$(cd "$(dirname "$0")" && pwd); root=${1:-$here/certs}
mkdir -p "$root/pr708" && cd "$root/pr708"
curl -s -f -L -o verify_r2.py https://raw.githubusercontent.com/aliuyar1234/verified-math-bounds/9b0914549e653c5e2d1e47b8a790f222b1d9d65c/176-no-three-in-line/verify_r2.py
shasum -a 256 -c "$here/SHA256SUMS"
${PY:-python3} -I "$here/extract.py" verify_r2.py .
