#!/bin/sh
# Build genecaller. Run from the genecaller/ directory.
set -e
cd "$(dirname "$0")"
mkdir -p bin
CXX="${CXX:-g++}"
$CXX -O3 -march=x86-64 -std=c++17 -fopenmp -o bin/genecaller src/genecaller.cpp
