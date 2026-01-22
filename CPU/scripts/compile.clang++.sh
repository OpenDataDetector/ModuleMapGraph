cmake -H. -B build/clang++ -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_CXX_FLAGS="-w -O3" -DCMAKE_PREFIX_PATH="${PY_PATHS}" -DCMAKE_INSTALL_PREFIX=install/clang++/CPU -DMMG_WITH_NUMPY_EXPORT=ON -DMMG_WITH_PYTORCH_EXPORT=ON
cmake --build build/clang++ -- -j
cmake --install build/clang++
