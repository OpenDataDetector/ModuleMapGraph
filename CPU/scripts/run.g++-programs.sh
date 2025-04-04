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
ln -sf $Tracking_path/build/g++/CPU $Tracking_path/build/bin
PS3='please choose a program to execute: '
programs=("Module Map Creator" "Module Map Creator (slurm)" "Module Map File Merger" "Module Map Cycles Cleaner" "Graph Builder" "Graph Builder (slurm)" "Track Builder" "Root Converter" "Return to main menu")
select opt in "${programs[@]}"; do
  case $opt in
    "Module Map Creator")
      source $Tracking_path/CPU/scripts/ModuleMapCreator.sh
      ;;
    "Module Map Creator (slurm)")
      source $Tracking_path/CPU/scripts/ModuleMapCreator.slurm.sh
      ;;
    "Module Map File Merger")
      source $Tracking_path/CPU/scripts/ModuleMapFileMerger.sh
      ;;
    "Module Map Cycles Cleaner")
      source $Tracking_path/CPU/scripts/ModuleMapCyclesCleaner.sh
      ;;
    "Graph Builder")
      source $Tracking_path/scripts/GraphBuilder.sh
      ;;
    "Graph Builder (slurm)")
      source $Tracking_path/CPU/scripts/GraphBuilder.slurm.sh
      ;;
    "Track Builder")
      source $Tracking_path/CPU/scripts/TrackBuilder.sh
      ;;
    "Root Converter")
      source $Tracking_path/CPU/scripts/root_converter.sh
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
