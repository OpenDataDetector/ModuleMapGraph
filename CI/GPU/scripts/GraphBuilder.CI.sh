#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2024-2026 COLLARD Christophe
#* copyright © 2024-2026 VALLIER Alexis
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

mm_file=/eos/atlas/atlascerngroupdisk/perf-idtracking/GNN4ITk/ATLAS-P2-RUN4-03-00-00_Rel.24/module_maps/v9/ttbar_single_part_MMTag_1p3p0/merged_ttbar_plus_singles_mmg1.3.0_cleaned_mean_rms_replaced_thr5_tol1e-10
feature_store_dir=/eos/atlas/atlascerngroupdisk/perf-idtracking/GNN4ITk/ModuleMapGraph_CI/feature_store/ttbar_uncorr/10evts

if [ "$dry_run" = true ]; then
    echo -e "\nSimple dry run of gpu graph builder"
    echo    "-----------------------------------"
    GraphBuilder.cu.exe --input-module-map=$mm_file --gpu-max-blocks=1024
else
    echo -e "\nSimple test run of gpu graph builder"
    echo    "------------------------------------"

    if [[ ! -d "graph_builder_ci_test" ]]; then
        mkdir graph_builder_ci_test
    fi
    
    GraphBuilder.cu.exe --input-module-map=$mm_file --gpu-max-blocks=1024 \
        --gpu-core=1 \
        --gpu-nb-events=1 \
        --input-dir=$feature_store_dir \
        --input-filename-pattern=ttbar_uncorr_pu200_v9_ \
        --output-dir=graph_builder_ci_test \
        --save-graph-on-disk-npz=True \
        --save-graph-on-disk-pyg=True \
        --save-graph-on-disk-csv=True
fi
