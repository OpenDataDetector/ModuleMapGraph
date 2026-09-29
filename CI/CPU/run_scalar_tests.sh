#!/usr/bin/env bash
# Run within the ROOT/compiler environment; output directory must be writable.
set -euo pipefail
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
scalar_test_dir=${1:?Usage: bash CI/CPU/run_scalar_tests.sh OUTPUT_DIRECTORY}
mkdir -p "$scalar_test_dir"
scalar_test_dir=$(realpath "$scalar_test_dir")
cd "$repo"
for name in scalar_statistics triplet_physics; do
    g++ -std=c++20 -Wall -Wextra -Werror -I CPU/include "CI/CPU/test_${name}.cpp" -o "$scalar_test_dir/test_${name}"
    "$scalar_test_dir/test_${name}"
done
g++ -std=c++20 -I CPU/include -I CPU/src $(root-config --cflags) CI/CPU/test_scalar_root.cpp $(root-config --libs) -o "$scalar_test_dir/test_scalar_root"
"$scalar_test_dir/test_scalar_root" "$scalar_test_dir/test.triplets.root"
uv run --no-project --python "$(command -v python3)" CI/CPU/test_scalar_conversion.py "$scalar_test_dir/test.triplets.root"
