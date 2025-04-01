#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Trace reconstruction in LHC
#* copyright © 2024 COLLARD Christophe
#* Laboratoire des 2 Infinis de Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

#exit on error
#set -e

# CTD2023 dataset
export year=$1

RED='\033[1;31m'
GREEN='\033[1;32m'
NC='\033[0m' # No Color

# test on a first dataset of 10 events
source $Tracking_path/CI/GPU/scripts/GraphBuilder.10evts.1.sh 1>/dev/null

# graph 10 events
for i in {1..9}
do
error_status=$(diff -q $Tracking_path/log/event00000000${i}_vertices.csv $Tracking_path/CI/GPU/data.$year/graphs$year-1/event00000000${i}_vertices.csv)
echo -n "graph vertices of event #$i:"
[[ $error_status == "" ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
error_status=$(diff -q $Tracking_path/log/event00000000${i}_edges.csv $Tracking_path/CI/GPU/data.$year/graphs$year-1/event00000000${i}_edges.csv)
echo -n "graph edges of event #$i:"
[[ $error_status == "" ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
done
error_status=$(diff -q $Tracking_path/log/event000000010_vertices.csv $Tracking_path/CI/GPU/data.$year/graphs$year-1/event000000010_vertices.csv)
echo -n "graph vertices of event #10:"
[[ $error_status == "" ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
error_status=$(diff -q $Tracking_path/log/event000000010_edges.csv $Tracking_path/CI/GPU/data.$year/graphs$year-1/event000000010_edges.csv)
echo -n "graph edges of event #10:"
[[ $error_status == "" ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"

source $Tracking_path/CI/GPU/scripts/GraphBuilder.10evts.2.sh 1>/dev/null

# graph 10 events
for i in {11..20}
do
error_status=$(diff -q $Tracking_path/log/event0000000${i}_vertices.csv $Tracking_path/CI/GPU/data.$year/graphs$year-2/event0000000${i}_vertices.csv)
echo -n "graph vertices of event #$i:"
[[ $error_status == "" ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
error_status=$(diff -q $Tracking_path/log/event0000000${i}_edges.csv $Tracking_path/CI/GPU/data.$year/graphs$year-2/event0000000${i}_edges.csv)
echo -n "graph edges of event #$i:"
[[ $error_status == "" ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
done
error_status=$(diff -q $Tracking_path/log/event000000020_vertices.csv $Tracking_path/CI/GPU/data.$year/graphs$year-2/event000000020_vertices.csv)
echo -n "graph vertices event #20:"
[[ $error_status == "" ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
error_status=$(diff -q $Tracking_path/log/event000000020_edges.csv $Tracking_path/CI/GPU/data.$year/graphs$year-2/event000000020_edges.csv)
echo -n "graph edges event #20:"
[[ $error_status == "" ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
