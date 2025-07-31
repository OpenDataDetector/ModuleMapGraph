cmake -H. -B build/mpi -DCMAKE_CXX_COMPILER=mpic++ -DCMAKE_CXX_FLAGS="-w -O3" -DCMAKE_PREFIX_PATH="${PY_PATHS}" -DUSE_MPI=ON -DCMAKE_INSTALL_PREFIX=install/MPI/CPU
cmake --build build/mpi -- -j 4
cmake --install build/mpi
