#!/bin/bash
set -euo pipefail

root_dir=$(cd "$(dirname "$0")/.." && pwd)
solver="$root_dir/thirdparty/ComCTQMC"
build_dir="$root_dir/build/minimal/comctqmc"

mkdir -p "$build_dir"

mpicxx -std=c++14 -O2 -DNDEBUG -DHAVE_MPI \
    "$solver/ctqmc/host/AlgebraHost.C" \
    "$solver/ctqmc/host/ctqmc.C" \
    -framework Accelerate \
    -o "$build_dir/CTQMC_MPI"
