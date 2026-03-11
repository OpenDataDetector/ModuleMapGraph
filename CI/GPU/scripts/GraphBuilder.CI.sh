#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2024, 2025, 2026 COLLARD Christophe
#* copyright © 2024, 2025, 2026 VALLIER Alexis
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

mm_file=/eos/atlas/atlascerngroupdisk/perf-idtracking/GNN4ITk/ATLAS-P2-RUN4-03-00-00_Rel.24/module_maps/v9/ttbar_single_part_MMTag_1p3p0/merged_ttbar_plus_singles_mmg1.3.0_cleaned_mean_rms_replaced_thr5_tol1e-10
feature_store_dir=/eos/atlas/atlascerngroupdisk/perf-idtracking/GNN4ITk/ModuleMapGraph_CI/feature_store/ttbar_uncorr/10evts
refdir=/eos/atlas/atlascerngroupdisk/perf-idtracking/GNN4ITk/ModuleMapGraph_CI/graphs_ref/ttbar_uncorr/10evts/gpu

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

    echo -e "\nComparing generated graphs to reference"
    echo    "---------------------------------------"

    for f in graph_builder_ci_test/*_edges.csv; do
        edges_fname=$(basename -- "$f")
        vertices_fname=${edges_fname/_edges.csv/_vertices.csv}
        i=${edges_fname#event0000000}
        i=${i%_edges.csv}
        compare_files $f $refdir/$edges_fname "graph edges event #$i:"
        compare_files graph_builder_ci_test/$vertices_fname $refdir/$vertices_fname "graph vertices event #$i:"
    done
fi
