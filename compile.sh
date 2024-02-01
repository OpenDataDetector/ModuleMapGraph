#!/bin/bash
#***************************************************************
#* Tracking project library - L2IT
#* Trace reconstruction in LHC
#* copyright © 2024 COLLARD Christophe
#* copyright © 2024 Centre National de la Recherche Scientifique
#* copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
#***************************************************************/

source configure.sh
PS3='please choose a compiler: '
compilers=("g++" "intel icpc" "mpic++" "nvcc" "Clean" "Return to main menu")
select opt in "${compilers[@]}"; do
  case $opt in
    "g++")
      source $Tracking_path/scripts/compile.g++.sh
      ;;
    "intel icpc")
      source $Tracking_path/scripts/compile.intel.sh
      ;;
    "mpic++")
      source $Tracking_path/MPI/scripts/compile.mpi.sh
      ;;
    "nvcc")
      source $Tracking_path/GPU/scripts/compile.nvcc.sh
      ;;
    "Clean")
      echo -e '\033[31m'
      read -p "Are you sure you want to erase all built versions ?" -n 1 -r
      echo -e '\033[0m'   # (optional) move to a new line
      if [[ $REPLY =~ ^[Yy]$ ]] 
      then
        source clean.sh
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
