#!/bin/sh
# Fetch the PR #743 archive (Zenodo 10.5281/zenodo.25133516) as DATA ONLY; nothing in it is executed.
set -e
mkdir -p dl && cd dl
curl -sL -o h9.tgz "https://zenodo.org/records/25133516/files/c37a-master-h9-lean4-2026-12-12.tar.gz?download=1"
M=$(md5 -q h9.tgz 2>/dev/null || md5sum h9.tgz | cut -d' ' -f1)
[ "$M" = "2ba7c54b5c6fca7a7392779373558119" ] || { echo "MD5 mismatch $M"; exit 1; }
mkdir -p x && tar -xzf h9.tgz -C x
cd .. && ${PY:-python3} -I extract.py dl/x/c37a-master-h9
