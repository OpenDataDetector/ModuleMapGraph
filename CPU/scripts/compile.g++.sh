cmake -H. -B build/g++ -DCMAKE_CXX_COMPILER=g++ -DCMAKE_CXX_FLAGS="-w -O3" -DCMAKE_PREFIX_PATH="${PY_PATHS}" -DCMAKE_INSTALL_PREFIX=install/g++/CPU -DWITH_NUMPY_EXPORT=ON -DWITH_PYTORCH_EXPORT=ON
cmake --build build/g++ -- -j 4
cmake --install build/g++