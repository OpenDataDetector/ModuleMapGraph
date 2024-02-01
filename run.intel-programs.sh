#!/bin/bash
#***************************************************************
#* Tracking project library - L2IT
#* Trace reconstruction in LHC
#* copyright © 2024 COLLARD Christophe
#* copyright © 2024 Centre National de la Recherche Scientifique
#* copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
#***************************************************************/

ln -sf $Tracking_path/build/intel/bin $Tracking_path/build
PS3='please choose a program to execute: '
programs=("Module Map Creator" "Module Map Creator (slurm)" "Module Map File Merger" "Graph Builder" "Graph Builder (slurm)" "Root Converter" "Quit")
select opt in "${programs[@]}"; do
  case $opt in
    "Module Map Creator")
      source $Tracking_path/scripts/ModuleMapCreator.sh
      ;;
    "Module Map Creator (slurm)")
      source $Tracking_path/scripts/ModuleMapCreator.slurm.sh
      ;;
    "Module Map File Merger")
      source $Tracking_path/MPI/scripts/ModuleMapFileMerger.sh
      ;;
    "Graph Builder")
      source $Tracking_path/scripts/GraphBuilder.sh
      ;;
    "Graph Builder (slurm)")
      source $Tracking_path/scripts/GraphBuilder.slurm.sh
      ;;
    "Root Converter")
      source $Tracking_path/GPU/scripts/root_converter.sh
      ;;
    "Quit")
      echo -e "\033[34mUser requested exit\033[0m"
      break
      ;;
    *) echo -e "\033[31minvalid option\033[0m $REPLY"
      ;;
  esac
  REPLY=
done
