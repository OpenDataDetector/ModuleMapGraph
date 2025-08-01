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

export year=$1

compare_files() {

    RED='\033[1;31m'
    GREEN='\033[1;32m'
    NC='\033[0m' # No Color

    file_new=$1
    file_ref=$2
    msg=$3
    diff -q "$file_new" "$file_ref"
    status=$?

    echo -n "$msg"
    [[ $status == 0 ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
}

# test on a first dataset of 10 events
source $Tracking_path/CI/CPU/scripts/ModuleMapCreator.10evts.1.sh 1>/dev/null
# MM doublet 10 events
compare_files $Tracking_path/log/ModuleMap.$year.10evts.1.doublets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.10events/ModuleMap.$year.10evts.1.doublets.txt "Module map doublet for 10 events:"
# MM triplet 10 other events
compare_files $Tracking_path/log/ModuleMap.$year.10evts.1.triplets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.10events/ModuleMap.$year.10evts.1.triplets.txt "Module map triplet for 10 events:"

# test on a second dataset of 10 events
source $Tracking_path/CI/CPU/scripts/ModuleMapCreator.10evts.2.sh 1>/dev/null
# MM doublet 10 events
compare_files $Tracking_path/log/ModuleMap.$year.10evts.2.doublets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.10events/ModuleMap.$year.10evts.2.doublets.txt "Module map doublet for 10 events:"
# MM triplet 10 other events
compare_files $Tracking_path/log/ModuleMap.$year.10evts.2.triplets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.10events/ModuleMap.$year.10evts.2.triplets.txt "Module map triplet for 10 events:"

# test MM merge
source $Tracking_path/CI/CPU/scripts/ModuleMapFileMerger.sh 1>/dev/null
# MM doublet 20 events
compare_files $Tracking_path/log/ModuleMap.$year.20evts.doublets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.20events/ModuleMap.$year.20evts.doublets.txt "Module Map File Merger - doublets:"

# MM doublet 20 events
compare_files $Tracking_path/log/ModuleMap.$year.20evts.triplets.txt $Tracking_path/CI/CPU/data.$year/MM.$year.20events/ModuleMap.$year.20evts.triplets.txt "Module Map File Merger - triplets:"
