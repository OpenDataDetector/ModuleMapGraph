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

dry_run=false
if [ "$1" == "--dry-run" ]; then
    dry_run=true
fi

# compare_files() {

#     RED='\033[1;31m'
#     GREEN='\033[1;32m'
#     NC='\033[0m' # No Color

#     file_new=$1
#     file_ref=$2
#     msg=$3
#     diff -q "$file_new" "$file_ref"
#     status=$?

#     echo -n "$msg"
#     [[ $status == 0 ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
# }

# # test on a first dataset of 10 events
# source $MMG_path/CI/CPU/scripts/GraphBuilder.10evts.1.sh $year 1>/dev/null

# echo "Files in $MMG_path/log:"
# ls $MMG_path/log

# # graph 10 events
# for i in {1..9}
# do
# compare_files $MMG_path/log/event00000000${i}_INPUT.txt $MMG_path/CI/CPU/data.$year/graphs$year-1/event00000000${i}_INPUT.txt "graph event #$i:"
# done
# compare_files $MMG_path/log/event000000010_INPUT.txt $MMG_path/CI/CPU/data.$year/graphs$year-1/event000000010_INPUT.txt "graph event #10:"

# # graph true 10 events
# for i in {1..9}
# do
# compare_files $MMG_path/log/event00000000${i}_TARGET.txt $MMG_path/CI/CPU/data.$year/graphs$year-1/event00000000${i}_TARGET.txt "graph true event #$i:"
# done
# compare_files $MMG_path/log/event000000010_TARGET.txt $MMG_path/CI/CPU/data.$year/graphs$year-1/event000000010_TARGET.txt "graph true event #10:"


# # test on a second dataset of 10 events
# source $MMG_path/CI/CPU/scripts/GraphBuilder.10evts.2.sh $year 1>/dev/null

# # graph 10 events
# for i in {11..20}
# do
# compare_files $MMG_path/log/event0000000${i}_INPUT.txt $MMG_path/CI/CPU/data.$year/graphs$year-2/event0000000${i}_INPUT.txt "graph event #$i:"
# done

# # graph true 10 events
# for i in {11..20}
# do
# compare_files $MMG_path/log/event0000000${i}_TARGET.txt $MMG_path/CI/CPU/data.$year/graphs$year-2/event0000000${i}_TARGET.txt "graph true event #$i:"
# done


mm_file=/eos/atlas/atlascerngroupdisk/perf-idtracking/GNN4ITk/ATLAS-P2-RUN4-03-00-00_Rel.24/module_maps/v9/ttbar_single_part_MMTag_1p3p0/merged_ttbar_plus_singles_mmg1.3.0_cleaned_mean_rms_replaced_thr5_tol1e-10

feature_store_dir=/eos/atlas/atlascerngroupdisk/perf-idtracking/GNN4ITk/ModuleMapGraph_CI/feature_store/ttbar_uncorr/10evts

if [ "$dry_run" = true ]; then
    echo -e "\nSimple dry run of cpu graph builder"
    echo    "-----------------------------------"
    GraphBuilder.exe --input-module-map=$mm_file
else
    echo -e "\nSimple test run of cpu graph builder"
    echo    "------------------------------------"
    
    if [[ ! -d "graph_builder_ci_test" ]]; then
        mkdir graph_builder_ci_test
    fi

    GraphBuilder.exe --input-module-map=$mm_file \
        --input-dir=$feature_store_dir \
        --input-filename-pattern=ttbar_uncorr_pu200_v9_ \
        --output-dir=graph_builder_ci_test \
        --save-graph-on-disk-npz=True \
        --save-graph-on-disk-pyg=True \
        --save-graph-on-disk-csv=True
fi

