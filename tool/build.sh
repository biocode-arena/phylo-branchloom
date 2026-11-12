#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
target="treebuild.build.$$"
trap 'if [ -f "$target" ]; then rm -- "$target"; fi' EXIT
g++ -O3 -march=native -ffast-math -static-libstdc++ -static-libgcc -fopenmp -std=c++17 main.cpp -o "$target"
chmod 755 "$target"
mv "$target" treebuild
