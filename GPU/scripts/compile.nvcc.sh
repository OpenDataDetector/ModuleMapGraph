cmake -H. -B build/nvcc -DCMAKE_CXX_COMPILER=nvcc -DBOOST_DIR="/sps/l2it/collard/boost/boost_1_84_0/stage/lib/cmake/BoostConfig.cmake" -DCMAKE_PREFIX_PATH="${PY_PATHS}"  #-DBOOST_ROOT:PATHNAME=/sps/l2it/collard/boost/boost_1_84_0/stage/lib/cmake/Boost-1.84.0/ #-DBoost_LIBRARY_DIRS:FILEPATH=${BOOST_PATH}/libs
cmake --build build/nvcc -- -j 4
#nvcc -std=c++14 -o bin/cuda_kernels.o -c src/cuda_kernels.cu
#nvcc -std=c++14 -o bin/main.o -c src/main.cu
#nvcc -o bin/main bin/cuda_kernels.o bin/main.o
