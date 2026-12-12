#!/bin/sh
# fetch the pinned commit of yangsong97/levine-hat-upper-bound as DATA (nothing in it is run). Usage: sh fetch.sh DIR
set -e; D=$1; mkdir -p "$D"; cd "$D"; git init -q; git remote add origin https://github.com/yangsong97/levine-hat-upper-bound.git 2>/dev/null || true
git -c core.hooksPath=/dev/null fetch -q --depth 1 origin 26299ff8926fd18c27701c717b3d821b49df9fa3
git -c core.hooksPath=/dev/null -c advice.detachedHead=false checkout -q FETCH_HEAD; git rev-parse HEAD
