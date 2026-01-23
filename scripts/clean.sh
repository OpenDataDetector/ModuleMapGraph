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
compilers=("clean g++ build" "clean clang++ build" "clean intel build" "clean mpi build" "clean nvcc build" "clean nvcc clang++ build" "clean nvc++ build" "clean all" "Return to main menu")
select opt in "${compilers[@]}"; do
  case $opt in
    "clean g++ build")
        rm -Rf $MMG_path/build/g++
        rm -Rf $MMG_path/install/g++
        ;;
    "clean clang++ build")
        rm -Rf $MMG_path/build/clang++
        rm -Rf $MMG_path/install/clang++
        ;;
    "clean intel build")
        rm -Rf $MMG_path/build/intel
        rm -Rf $MMG_path/install/intel
        ;;
    "clean mpi build")
        rm -Rf $MMG_path/build/mpi
        rm -Rf $MMG_path/install/mpi
        ;;
    "clean nvcc build")
        rm -Rf $MMG_path/build/nvcc
        rm -Rf $MMG_path/install/nvcc
        ;;
    "clean nvcc clang++ build")
        rm -Rf $MMG_path/build/nvcc-clang++
        rm -Rf $MMG_path/install/nvcc-clang++
        ;;
    "clean nvc++ build")
        rm -Rf $MMG_path/build/nvc++
        rm -Rf $MMG_path/install/nvc++
        ;;
    "clean all")
      echo -e '\033[31m'
      read -p "Are you sure you want to erase all built versions ?" -n 1 -r
      echo -e '\033[0m'   # (optional) move to a new line
      if [[ $REPLY =~ ^[Yy]$ ]] 
      then
        rm -Rf $MMG_path/build
      fi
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
