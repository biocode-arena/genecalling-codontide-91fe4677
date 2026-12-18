#!/bin/sh
# run.sh <genome.fna> <out.gff3> <threads> [extra k=v params...]
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
IN="$1"
OUT="$2"
TH="$3"
shift 3 2>/dev/null || true
if [ ! -x "$HERE/bin/genecaller" ]; then
  sh "$HERE/build.sh" >/dev/null 2>&1 || true
fi
if [ ! -x "$HERE/bin/genecaller" ]; then
  mkdir -p "$HERE/bin"
  g++ -O3 -std=c++17 -fopenmp -o "$HERE/bin/genecaller" "$HERE/src/genecaller.cpp"
fi
exec "$HERE/bin/genecaller" "$IN" "$OUT" "$TH" "$@"
