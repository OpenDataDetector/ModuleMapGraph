#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2024 COLLARD Christophe
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

PS3='please choose a compiler: '
compilers=("g++" "g++ & gprof" "clang++" "intel icpc" "mpic++" "nvcc" "nvc++" "Clean" "Return to main menu")
select opt in "${compilers[@]}"; do
  case $opt in
    "g++")
      source $Tracking_path/CPU/scripts/compile.g++.sh
      ;;
    "g++ & gprof")
      source $Tracking_path/CPU/scripts/compile.g++.gprof.sh
      ;;
    "clang++")
      source $Tracking_path/CPU/scripts/compile.clang++.sh
      ;;
    "intel icpc")
      source $Tracking_path/CPU/scripts/compile.intel.sh
      ;;
    "mpic++")
      source $Tracking_path/MPI/scripts/compile.mpi.sh
      ;;
    "nvcc")
      source $Tracking_path/GPU/scripts/compile.nvcc.sh
      ;;
    "nvc++")
      source $Tracking_path/GPU/scripts/compile.nvc++.sh
      ;;
    "Clean")
      source $Tracking_path/scripts/clean.sh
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
