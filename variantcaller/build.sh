#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$DIR/bin"

CXX="${CXX:-g++}"
CXXFLAGS=(-O3 -std=c++23 -fopenmp -fno-math-errno -fno-trapping-math -Wall -Wextra)

if "$CXX" -march=native -x c++ - -fsyntax-only </dev/null >/dev/null 2>&1; then
    CXXFLAGS+=(-march=native)
fi

"$CXX" "${CXXFLAGS[@]}" \
    -I"$DIR/src" \
    "$DIR/src/bam_io.cpp" \
    "$DIR/src/pileup_phase.cpp" \
    "$DIR/src/haplotype_hmm.cpp" \
    "$DIR/src/genotype_vcf.cpp" \
    "$DIR/src/main.cpp" \
    -ldl \
    -o "$DIR/bin/crestcall"
