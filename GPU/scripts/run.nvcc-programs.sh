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

[[ -d build/bin ]] && rm build/bin
ln -sf $Tracking_path/build/nvcc/bin $Tracking_path/build/bin
[[ -d build/lib ]] && rm build/lib
ln -sf $Tracking_path/build/nvcc/lib $Tracking_path/build/lib
[[ -d OUTPUT_DIR_GEN ]] && rm -Rf OUTPUT_DIR_GEN
mkdir OUTPUT_DIR_GEN
PS3='please choose a program to execute: '
programs=("Graph Builder" "Graph Builder (slurm)" "Walk Through" "Track Builder" "Return to main menu")
select opt in "${programs[@]}"; do
  case $opt in
    "Graph Builder")
      source $Tracking_path/scripts/GraphBuilder.sh
      ;;
    "Graph Builder (slurm)")
      source $Tracking_path/GPU/scripts/GraphBuilder.slurm.sh
      ;;
    "Walk Through")
      source $Tracking_path/GPU/scripts/WalkThrough.sh
      ;;
    "Track Builder")
      source $Tracking_path/CPU/scripts/TrackBuilder.sh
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
