#!/bin/bash
#***************************************************************
#* Tracking project library - L2IT
#* Trace reconstruction in LHC
#* copyright © 2024 COLLARD Christophe
#* copyright © 2024 Centre National de la Recherche Scientifique
#* copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
#***************************************************************/

[[ -d build/bin ]] && rm build/bin
ln -sf $Tracking_path/build/g++/CPU $Tracking_path/build/bin
PS3='please choose a program to execute: '
programs=("Module Map Creator" "Module Map Creator (slurm)" "Module Map File Merger" "Module Map Cycles Cleaner" "Graph Builder" "Graph Builder (slurm)" "Root Converter" "Return to main menu")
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
