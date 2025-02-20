#!/bin/bash
#***************************************************************
#* Tracking project library - L2IT
#* Trace reconstruction in LHC
#* copyright © 2024 COLLARD Christophe
#* copyright © 2024 Centre National de la Recherche Scientifique
#* copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
#***************************************************************/

[[ -d build/bin ]] && rm build/bin
ln -sf $Tracking_path/build/nvcc/bin $Tracking_path/build/bin
[[ -d build/lib ]] && rm build/lib
ln -sf $Tracking_path/build/nvcc/lib $Tracking_path/build/lib
[[ -d OUTPUT_DIR_GEN ]] && rm -Rf OUTPUT_DIR_GEN
mkdir OUTPUT_DIR_GEN
PS3='please choose a program to execute: '
programs=("Graph Builder" "Graph Builder (slurm)" "GBH" "Walk Through" "Return to main menu")
select opt in "${programs[@]}"; do
  case $opt in
    "Graph Builder")
      source $Tracking_path/scripts/GraphBuilder.sh
      ;;
    "Graph Builder (slurm)")
      source $Tracking_path/GPU/scripts/GraphBuilder.slurm.sh
      ;;
    "GBH")
      source $Tracking_path/scripts/GraphBuilder.Heberth.sh
      ;;
    "Walk Through")
      source $Tracking_path/GPU/scripts/WalkThrough.sh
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
