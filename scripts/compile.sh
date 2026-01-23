#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2024,2025,2026 COLLARD Christophe
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

PS3='please choose a compiler: '
compilers=("g++" "g++ & gprof" "clang++" "intel icpc" "mpic++" "nvcc-g++" "nvcc-clang++" "nvc++" "Clean" "Return to main menu")
select opt in "${compilers[@]}"; do
  case $opt in
    "g++")
      source $MMG_path/CPU/scripts/compile.g++.sh
      ;;
    "g++ & gprof")
      source $MMG_path/CPU/scripts/compile.g++.gprof.sh
      ;;
    "clang++")
      source $MMG_path/CPU/scripts/compile.clang++.sh
      ;;
    "intel icpc")
      source $MMG_path/CPU/scripts/compile.intel.sh
      ;;
    "mpic++")
      source $MMG_path/MPI/scripts/compile.mpi.sh
      ;;
    "nvcc-g++")
      source $MMG_path/GPU/scripts/compile.nvcc.sh
      ;;
    "nvcc-clang++")
      source $MMG_path/GPU/scripts/compile.nvcc-clang++.sh
      ;;
    "nvc++")
      source $MMG_path/GPU/scripts/compile.nvc++.sh
      ;;
    "Clean")
      source $MMG_path/scripts/clean.sh
      ;;
    "Return to main menu")
      echo -e "\033[34mMain Menu\033[0m"
      break
      ;;
    *) echo -e "\033[31minvalid option\033[0m $REPLY"
      ;;
  esac
  REPLY=
done
