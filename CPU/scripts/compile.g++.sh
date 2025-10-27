cmake -H. -B build/g++ -DCMAKE_CXX_COMPILER=g++ -DCMAKE_CXX_FLAGS="-w -O3" -DCMAKE_PREFIX_PATH="${PY_PATHS}" -DCMAKE_INSTALL_PREFIX=install/g++/CPU -DMMG_WITH_NUMPY_EXPORT=ON -DMMG_WITH_PYTORCH_EXPORT=ON
cmake --build build/g++ -- -j
cmake --install build/g++