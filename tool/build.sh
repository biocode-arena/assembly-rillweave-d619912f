#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
"${CXX:-g++}" -O3 -DNDEBUG -std=c++17 -fopenmp -pthread src.cpp -o weave
