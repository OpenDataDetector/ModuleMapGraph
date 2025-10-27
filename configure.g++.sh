#!/bin/sh -i
#***********************************************************************
 # Module Map Graph library
 # Track reconstruction for HEP
 # copyright © 2024,2025 COLLARD Christophe
 # Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 #
 # This Source Code Form is subject to the terms of the Mozilla Public
 # License, v. 2.0. If a copy of the MPL was not distributed with this
 # file, You can obtain one at https://mozilla.org/MPL/2.0/.
 #**********************************************************************/

source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc11-opt/setup.sh
script_dir=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
export MMG_path=$script_dir
export PATH=$PATH:$MMG_path/install/g++/CPU/bin
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$MMG_path/install/g++/CPU/lib:$MMG_path/install/g++/CPU/lib64
echo -e 'installation path:' $MMG_path
