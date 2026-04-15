#!/bin/bash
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


# This script is used to setup the environment for building and running the MMG library.
# It sources the appropriate LCG release via cvmfs depending on the target (CPU or GPU) and the compiler (gcc or clang for CPU, nvcc for GPU).
# It also sets the PATH and LD_LIBRARY_PATH environment variables to include the MMG installation directories.

compiler=${1:-'gcc14'}
lcg_release=LCG_${2:-'107'}
os=${3:-'el9'}

if [[ $os != 'el9' ]] && [[ $os != 'el8' ]];then
    echo "Unsupported OS $os, please use either 'el9' or 'el8'"
    return 1
fi

if [[ $os == 'el8' ]] && [[ $compiler != 'gcc11' ]];then
    echo "Unsupported compiler $compiler for OS $os, please use 'gcc11'"
    return 1
fi

if [[ $lcg_release != 'LCG_107' ]] && [[ $lcg_release != 'LCG_108' ]] && [[ $lcg_release != 'LCG_108a_ATLAS_9' ]] && [[ $lcg_release != 'LCG_109' ]];then
    echo "Unsupported LCG release $lcg_release, please use either 'LCG_107', 'LCG_108', 'LCG_108a_ATLAS_9' or 'LCG_109'"
    return 1
fi

if [[ $lcg_release != 'LCG_107' ]] && [[ $compiler == 'gcc11' ]];then
    echo "Unsupported compiler $compiler for LCG release $lcg_release, please use either 'gcc13' or 'gcc14', 'gcc15' or 'clang19'"
    return 1
fi

if [[ $compiler != 'gcc11' ]] && [[ $compiler != 'gcc13' ]] && [[ $compiler != 'gcc14' ]] && [[ $compiler != 'gcc15' ]] && [[ $compiler != 'clang19' ]] && [[ $compiler != 'mpi' ]] && [[ $compiler != 'nvcc' ]] && [[ $compiler != 'nvcc-pytorch' ]] && [[ $compiler != 'nvcc-timing-debug' ]];then
    echo "Unsupported compiler $compiler for OS $os, please use either 'gcc11', 'gcc13', 'gcc14', 'gcc15', 'clang19', 'mpi', 'nvcc', 'nvcc-pytorch' or 'nvcc-timing-debug'"
    return 1
fi

lcg_compiler=$compiler-opt

# deal with MPI specific case
if [[ $compiler == 'mpi' ]];then
    lcg_compiler=gcc14-opt
fi

lcg_platform=x86_64-${os}-${lcg_compiler}

ext=$compiler/CPU

# deal with GPU specific case
if [[ $compiler == 'nvcc' ]] || [[ $compiler == 'nvcc-pytorch' ]] || [[ $compiler == 'nvcc-timing-debug' ]];then

    if [[ $lcg_release != 'LCG_108a_ATLAS_9' ]];then
        lcg_release=${lcg_release}_cuda    
    fi
    

    if [[ $lcg_release == 'LCG_107_cuda' ]];then
        lcg_compiler=gcc11-opt
    elif [[ $lcg_release == 'LCG_108_cuda'  ]] || [[ $lcg_release == 'LCG_109_cuda' ]];then
        lcg_compiler=gcc13-opt
    elif [[ $lcg_release == 'LCG_108a_ATLAS_9' ]];then
        lcg_compiler=gcc14-opt
    else
        echo "Unsupported LCG release $lcg_release for GPU, please use either 'LCG_107_cuda', 'LCG_108_cuda', 'LCG_108a_ATLAS_9' or 'LCG_109_cuda'"
        return 1
    fi

    lcg_platform=x86_64-${os}-${lcg_compiler}
    ext=$compiler
fi

lcg_view=/cvmfs/sft.cern.ch/lcg/views/${lcg_release}/${lcg_platform}
echo -e setup location: $lcg_view
source ${lcg_view}/setup.sh

# Env variables to be used by cmake presets
export MMG_COMPILER=$compiler

python_version=$(python -c "import sys; print(f'{sys.version_info.major}.{sys.version_info.minor}')")
export MMG_PY_PATHS=$lcg_view/lib/python${python_version}/site-packages

# Include the MMG installation path in the PATH and LD_LIBRARY_PATH environment variables
export MMG_path=$(pwd)
export PATH=$PATH:$MMG_path/install/$ext/bin
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$MMG_path/install/$ext/lib:$MMG_path/install/$ext/lib64
echo -e 'installation path:' $MMG_path/install/$ext/bin
