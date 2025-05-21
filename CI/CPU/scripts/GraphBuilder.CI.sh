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
source $Tracking_path/CI/CPU/scripts/GraphBuilder.10evts.1.sh $year 1>/dev/null

echo "Files in $Tracking_path/log:"
ls $Tracking_path/log

# graph 10 events
for i in {1..9}
do
compare_files $Tracking_path/log/event00000000${i}_INPUT.txt $Tracking_path/CI/CPU/data.$year/graphs$year-1/event00000000${i}_INPUT.txt "graph event #$i:"
done
compare_files $Tracking_path/log/event000000010_INPUT.txt $Tracking_path/CI/CPU/data.$year/graphs$year-1/event000000010_INPUT.txt "graph event #10:"

# graph true 10 events
for i in {1..9}
do
compare_files $Tracking_path/log/event00000000${i}_TARGET.txt $Tracking_path/CI/CPU/data.$year/graphs$year-1/event00000000${i}_TARGET.txt "graph true event #$i:"
done
compare_files $Tracking_path/log/event000000010_TARGET.txt $Tracking_path/CI/CPU/data.$year/graphs$year-1/event000000010_TARGET.txt "graph true event #10:"


# test on a second dataset of 10 events
source $Tracking_path/CI/CPU/scripts/GraphBuilder.10evts.2.sh $year 1>/dev/null

# graph 10 events
for i in {11..20}
do
compare_files $Tracking_path/log/event0000000${i}_INPUT.txt $Tracking_path/CI/CPU/data.$year/graphs$year-2/event0000000${i}_INPUT.txt "graph event #$i:"
done

# graph true 10 events
for i in {11..20}
do
compare_files $Tracking_path/log/event0000000${i}_TARGET.txt $Tracking_path/CI/CPU/data.$year/graphs$year-2/event0000000${i}_TARGET.txt "graph true event #$i:"
done
