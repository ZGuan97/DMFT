#!/bin/bash
set -euo pipefail

root_dir=$(cd "$(dirname "$0")/.." && pwd)
solver="$root_dir/thirdparty/ComCTQMC"
build_dir="$root_dir/build/minimal/comctqmc"

mkdir -p "$build_dir"

clang++ -std=c++14 -O2 -DNDEBUG \
    "$solver/ctqmc/host/AlgebraHost.C" \
    "$solver/ctqmc/host/ctqmc.C" \
    -framework Accelerate \
    -o "$build_dir/CTQMC"

clang++ -std=c++14 -O2 -DNDEBUG \
    "$solver/evalsim/EvalSim.C" \
    -framework Accelerate \
    -o "$build_dir/EVALSIM"
