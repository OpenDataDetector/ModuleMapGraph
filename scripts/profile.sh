#!/bin/bash
#***************************************************************
#* Tracking project library - L2IT
#* Trace reconstruction in LHC
#* copyright © 2024 COLLARD Christophe
#* copyright © 2024 Centre National de la Recherche Scientifique
#* copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
#***************************************************************/

ln -sf $Tracking_path/build/g++/bin $Tracking_path/build
PS3='please choose a program to profile: '
programs=("Module Map Creator" "Module Map File Merger" "Graph Builder" "Graph Builder (GPU vs)" "Root Converter" "Return to main menu")
select opt in "${programs[@]}"; do
  case $opt in
    "Module Map Creator")
      source $Tracking_path/scripts/compile.g++.gprof.sh
      source $Tracking_path/scripts/ModuleMapCreator.sh
      gprof source $Tracking_path/scripts/ModuleMapCreator.sh > ModuleMapCreator.gprof
      echo -e log written in file ModuleMapCreator.gprof
      ;;
    "Module Map File Merger")
      source $Tracking_path/scripts/compile.g++.gprof.sh
      source $Tracking_path/MPI/scripts/ModuleMapFileMerger.sh
      gprof source $Tracking_path/MPI/scripts/ModuleMapFileMerger.sh > ModuleMapFileMerger.gprof
      echo -e log written in file ModuleMapFile Merger.gprof
      ;;
    "Graph Builder")
      source $Tracking_path/scripts/compile.g++.gprof.sh
      source $Tracking_path/scripts/GraphBuilder.sh
      gprof $Tracking_path/build/bin/GraphBuilder.exe > GraphBuilder.gprof
      echo -e log written in file GraphBuilder.gprof
      ;;
    "Graph Builder (GPU vs)")
      ncu -o profile $Tracking_path/build/bin/GraphBuilder.exe
    ;;
    "Root Converter")
      source $Tracking_path/scripts/compile.g++.gprof.sh
      source $Tracking_path/GPU/scripts/root_converter.sh
      gprof source $Tracking_path/GPU/scripts/root_converter.sh > RootConverter.gprof
      echo -e log written in file RootConverter.gprof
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
