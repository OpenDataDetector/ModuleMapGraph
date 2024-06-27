#!/bin/bash
#***************************************************************
#* Tracking project library - L2IT
#* Trace reconstruction in LHC
#* copyright © 2024 COLLARD Christophe
#* copyright © 2024 Centre National de la Recherche Scientifique
#* copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
#***************************************************************/

#exit on error
#set -e

# CTD2023 dataset
export year=2023

# test on a first dataset of 10 events
source $Tracking_path/CI/CPU/scripts/ModuleMapCreator.10evts.1.sh 1>/dev/null
# MM doublet 10 events
error_status=$(diff -q $Tracking_path/log/ModuleMap.$year.10evts.1.doublets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.10events/ModuleMap.$year.10evts.1.doublets.txt)
echo -n "Module map doublet for 10 events:"
[[ $error_status == "" ]] && echo -e "\033[1;32m OK \033[1;0m" || echo -e "\033[1;31m Failed \033[1;m"
# MM triplet 10 other events
error_status=$(diff -q $Tracking_path/log/ModuleMap.$year.10evts.1.triplets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.10events/ModuleMap.$year.10evts.1.triplets.txt)
echo -n "Module map triplet for 10 events:"
[[ $error_status == "" ]] && echo -e "\033[1;32m OK \033[1;0m" || echo -e "\033[1;31m Failed \033[1;m"

# test on a second dataset of 10 events
source $Tracking_path/CI/CPU/scripts/ModuleMapCreator.10evts.2.sh 1>/dev/null
# MM doublet 10 events
error_status=$(diff -q $Tracking_path/log/ModuleMap.$year.10evts.2.doublets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.10events/ModuleMap.$year.10evts.2.doublets.txt)
echo -n "Module map doublet for 10 events:"
[[ $error_status == "" ]] && echo -e "\033[1;32m OK \033[1;0m" || echo -e "\033[1;31m Failed \033[1;m"
# MM triplet 10 other events
error_status=$(diff -q $Tracking_path/log/ModuleMap.$year.10evts.2.triplets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.10events/ModuleMap.$year.10evts.2.triplets.txt)
echo -n "Module map triplet for 10 events:"
[[ $error_status == "" ]] && echo -e "\033[1;32m OK \033[1;0m" || echo -e "\033[1;31m Failed \033[1;m"

# test MM merge
source $Tracking_path/CI/CPU/scripts/ModuleMapFileMerger.sh 1>/dev/null
# MM doublet 20 events
error_status=$(diff -q $Tracking_path/log/ModuleMap.$year.20evts.doublets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.20events/ModuleMap.$year.20evts.doublets.txt)
echo -n "Module Map File Merger - doublets:"
[[ $error_status == "" ]] && echo -e "\033[1;32m OK \033[1;0m" || echo -e "\033[1;31m Failed \033[1;m"
# MM doublet 20 events
error_status=$(diff -q $Tracking_path/log/ModuleMap.$year.20evts.triplets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.20events/ModuleMap.$year.20evts.triplets.txt)
echo -n "Module Map File Merger - triplets:"
[[ $error_status == "" ]] && echo -e "\033[1;32m OK \033[1;0m" || echo -e "\033[1;31m Failed \033[1;m"


#result of test
#exit_code=$?
#if [[ $exit_status -eq 0 ]]; then
#    echo -e "\033[1;32mTests completed successfully \033[1;0m"
#else
#    echo -e "\033[1;31mTests failed \033[1;0m"
#fi
