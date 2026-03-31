#!/usr/bin/bash
#***********************************************************************
# Module Map Graph library
# Track reconstruction for HEP
# copyright © 2024, 2025, 2026 COLLARD Christophe
# copyright © 2024, 2025, 2026 VALLIER Alexis
# Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#**********************************************************************/

compiler=$MMG_COMPILER

if [[ $compiler == 'gcc11' ]] || [[ $compiler == 'gcc13' ]] || [[ $compiler == 'gcc14' ]] || [[ $compiler == 'gcc15' ]];then
    preset='g++'
elif [[ $compiler == 'clang19' ]];then
    preset='clang++'
elif [[ $compiler == 'mpi' ]];then
    preset='mpi'
elif [[ $compiler == 'nvcc' ]];then
    preset='nvcc'
elif [[ $compiler == 'nvcc-pytorch' ]];then
    preset='nvcc-pytorch'
elif [[ $compiler == 'nvcc-timing-debug' ]];then
    preset='nvcc-timing-debug'
else
    echo "Unsupported compiler $compiler, please use either 'gcc11', 'gcc13', 'gcc14', 'gcc15', 'clang19', 'nvcc', 'nvcc-pytorch' or 'nvcc-timing-debug'"
    exit 1
fi

cmake --preset $preset
cmake --build --preset $preset
cmake --install build/$MMG_COMPILER