# cmake -H. -Bbuild -DCMAKE_INCLUDE_PATH="/sps/l2it/collard/python.env/lib64/python3.9/site-packages/torch/include/torch/" # -DCMAKE_CXX_COMPILER=g++
cmake -H. -Bbuild -DCMAKE_CXX_COMPILER=mpic++ -DCMAKE_PREFIX_PATH="${PY_PATHS}/torch/share/cmake/Torch/"
cmake --build build -- -j 4

