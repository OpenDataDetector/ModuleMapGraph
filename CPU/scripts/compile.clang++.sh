cmake -H. -B build/clang++ -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_PREFIX_PATH="${PY_PATHS}" -DWITH_NUMPY_EXPORT=ON -DWITH_PYTORCH_EXPORT=ON
cmake --build build/clang++ -- -j
cmake --install build/clang++
