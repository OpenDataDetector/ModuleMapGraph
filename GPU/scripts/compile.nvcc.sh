cmake -H. -B build/nvcc -DCMAKE_CXX_COMPILER=nvcc -DCMAKE_PREFIX_PATH="${PY_PATHS}/torch/share/cmake/Torch/"
cmake --build build/nvcc -- -j 4

