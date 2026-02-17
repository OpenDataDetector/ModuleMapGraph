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

[[ -d install/bin ]] && rm install/bin
ln -sf $MMG_path/install/g++/CPU/bin $MMG_path/install/bin
[[ -d install/lib ]] && rm install/lib
ln -sf $MMG_path/install/g++/CPU/lib $MMG_path/install/lib
[[ -d install/lib64 ]] && rm install/lib64
ln -sf $MMG_path/install/g++/CPU/lib64 $MMG_path/install/lib64
[[ -d OUTPUT_DIR_GEN ]] && rm -Rf OUTPUT_DIR_GEN
mkdir OUTPUT_DIR_GEN
export ext="exe"
PS3='please choose a program to execute: '
programs=("Module Map Creator" "Module Map Creator (slurm)" "Module Map File Merger" "Module Map Cycles Cleaner" "Graph Builder" "Graph Builder (slurm)" "Strip Hit Pair" "Track Builder" "Root Converter" "Return to main menu")
select opt in "${programs[@]}"; do
  case $opt in
    "Module Map Creator")
      source $MMG_path/CPU/scripts/ModuleMapCreator.sh
      ;;
    "Module Map Creator (slurm)")
      source $MMG_path/CPU/scripts/ModuleMapCreator.slurm.sh
      ;;
    "Module Map File Merger")
      source $MMG_path/CPU/scripts/ModuleMapFileMerger.sh
      ;;
    "Module Map Cycles Cleaner")
      source $MMG_path/CPU/scripts/ModuleMapCyclesCleaner.sh
      ;;
    "Graph Builder")
      source $MMG_path/scripts/GraphBuilder.sh
      ;;
    "Graph Builder (slurm)")
      source $MMG_path/CPU/scripts/GraphBuilder.slurm.sh
      ;;
    "Strip Hit Pair")
      source $MMG_path/CPU/scripts/StripHitPair.sh
      ;;
    "Track Builder")
      source $MMG_path/CPU/scripts/TrackBuilder.sh
      ;;
    "Root Converter")
      source $MMG_path/CPU/scripts/root_converter.sh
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
