cmake -H. -B build/nvcc -DCMAKE_CXX_COMPILER=nvcc -DCMAKE_PREFIX_PATH="${PY_PATHS}"
#cmake --build build/nvcc -- -j 4
#nvcc -O3 -c device.cu
#nvcc -std=c++17 -O3 -c host.cpp
#nvcc -o tester device.o host.o
BIN=build/nvcc/bin
mkdir $BIN
nvcc -std=c++11 -o ${BIN}/memoryscheduler.o -c ${PWD}/GPU/src/memoryscheduler.cu -DTHRUST_IGNORE_DEPRECATED_CPP_DIALECT -DCUB_IGNORE_DEPRECATED_CPP_DIALECT
nvcc -std=c++11 -o ${BIN}/datatypes.o -c ${PWD}/GPU/src/datatypes.cu -DTHRUST_IGNORE_DEPRECATED_CPP_DIALECT -DCUB_IGNORE_DEPRECATED_CPP_DIALECT
nvcc -std=c++11 -o ${BIN}/triplet_finder.o -c ${PWD}/GPU/src/triplet_finder.cu -DTHRUST_IGNORE_DEPRECATED_CPP_DIALECT -DCUB_IGNORE_DEPRECATED_CPP_DIALECT
nvcc -g -G -std=c++11 -o ${BIN}/utility.o -c ${PWD}/GPU/src/utility.cu -DTHRUST_IGNORE_DEPRECATED_CPP_DIALECT -DCUB_IGNORE_DEPRECATED_CPP_DIALECT
nvcc -std=c++11 -o ${BIN}/main.o -c ${PWD}/GPU/utils/main.cu -DTHRUST_IGNORE_DEPRECATED_CPP_DIALECT -DCUB_IGNORE_DEPRECATED_CPP_DIALECT
nvcc -std=c++17 -o ${BIN}/tracking.exe ${PWD}/GPU/utils/GraphBuilder.cu
nvcc -o ${BIN}/main ${BIN}/triplet_finder.o ${BIN}/datatypes.o ${BIN}/memoryscheduler.o ${BIN}/utility.o ${BIN}/main.o -DTHRUST_IGNORE_DEPRECATED_CPP_DIALECT -DCUB_IGNOR
