#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
: "${PYTHON:=python3}"
: "${CXX:=g++}"
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/enclose"; rmdir "$tmp"' EXIT
"$CXX" -O3 -std=c++17 -fno-fast-math -ffp-contract=off enclose.cpp -o "$tmp/enclose"
"$tmp/enclose"
"$PYTHON" check.py
