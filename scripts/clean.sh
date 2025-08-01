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
compilers=("clean g++ build" "clean intel build" "clean mpi build" "clean nvcc build" "clean nvc++ build" "clean all" "Return to main menu")
select opt in "${compilers[@]}"; do
  case $opt in
    "clean g++ build")
        rm -Rf $Tracking_path/build/g++
        ;;
    "clean intel build")
        rm -Rf $Tracking_path/build/intel
        ;;
    "clean mpi build")
        rm -Rf $Tracking_path/build/mpi
        ;;
    "clean nvcc build")
        rm -Rf $Tracking_path/build/nvcc
        ;;
    "clean nvc++ build")
        rm -Rf $Tracking_path/build/nvc++
        ;;
    "clean all")
      echo -e '\033[31m'
      read -p "Are you sure you want to erase all built versions ?" -n 1 -r
      echo -e '\033[0m'   # (optional) move to a new line
      if [[ $REPLY =~ ^[Yy]$ ]] 
      then
        rm -Rf $Tracking_path/build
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
