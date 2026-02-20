#CMake command with timing + debug
#cmake -H. -B build/nvcc -DCMAKE_CXX_FLAGS="-w -Ofast" -DCMAKE_CUDA_FLAGS=" -w -pthread -lstdc++fs -O3 -allow-unsupported-compiler" -DCMAKE_POSITION_INDEPENDENT_CODE=OFF -DCMAKE_CXX_COMPILER=g++ -DCMAKE_CUDA_COMPILER=nvcc -DMMG_USE_CUDA=ON -DMMG_WITH_PYTORCH_EXPORT=NO -DMMG_MMG_USE_CUDA_LAUNCH_BOUNDS=YES -DCMAKE_INSTALL_PREFIX=install/nvcc/ -DMMG_ENABLE_TIMING=ON -DMMG_ENABLE_DEBUG=ON
# CMake command for production code
cmake -H. -B build/nvcc -DCMAKE_CXX_FLAGS="-w -Ofast" -DCMAKE_CUDA_FLAGS=" -w -pthread -lstdc++fs -O3 -allow-unsupported-compiler" -DCMAKE_POSITION_INDEPENDENT_CODE=OFF -DCMAKE_CXX_COMPILER=g++ -DCMAKE_CUDA_COMPILER=nvcc -DMMG_USE_CUDA=ON -DMMG_WITH_PYTORCH_EXPORT=NO -DMMG_MMG_USE_CUDA_LAUNCH_BOUNDS=YES -DCMAKE_INSTALL_PREFIX=install/nvcc/ -DMMG_ENABLE_TIMING=OFF
cmake --build build/nvcc -- -j
cmake --install build/nvcc
[[ ! -d $MMG_path/build/nvcc ]] && mkdir $MMG_path/build/nvcc
BIN=build/nvcc/bin
LIB=build/nvcc/lib
mkdir $BIN
mkdir $LIB
