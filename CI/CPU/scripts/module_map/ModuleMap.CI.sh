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


compare_files() {

    RED='\033[1;31m'
    GREEN='\033[1;32m'
    NC='\033[0m' # No Color

    file_new=$1
    file_ref=$2
    msg=$3

    python python/module_map/compare_module_maps.py $file_new $file_ref || exit 1
    
    status=$?

    echo -n "$msg"
    [[ $status == 0 ]] && echo -e "${GREEN} OK ${NC}" || echo -e "${RED} Failed ${NC}"
}

echo -e "\nComputing raw module map from dumps"
echo    "-----------------------------------"
python python/module_map/compute_module_map_from_dumps.py \
    -i CI/CPU/scripts/module_map/dump_list.txt \
    -d run_ci -o mm_ci_test


echo -e "\nComputing mean rms module map"
echo    "------------------------------"
# For acorn 
python python/module_map/post_process_module_map_mean_rms.py \
    -i run_ci/mm_ci_test.triplets.root -o run_ci/mm_ci_test_cleaned_meanrms_computed.triplets.root


# For Module Map Graph
python python/module_map/post_process_module_map_mean_rms.py \
    -i run_ci/mm_ci_test.triplets.root -o run_ci/mm_ci_test_cleaned_meanrms_replaced_thr5_tol1e-10.triplets.root \
    -n 5 -t 1e-10

python python/module_map/make_doublets_mm.py \
    -i  run_ci/mm_ci_test_cleaned_meanrms_replaced_thr5_tol1e-10.triplets.root


echo -e "\nComparing computed module maps to reference"
echo    "--------------------------------------------"

refdir=/eos/atlas/atlascerngroupdisk/perf-idtracking/GNN4ITk/ModuleMapGraph_CI/module_map_ref

compare_files run_ci/mm_ci_test.triplets.root \
    $refdir/mm_ci_ref.triplets.root \
    "Raw triplet module map"
    
compare_files run_ci/mm_ci_test.doublets.root \
    $refdir/mm_ci_ref.doublets.root \
    "Raw doublet module map"

compare_files run_ci/mm_ci_test_cleaned_meanrms_computed.triplets.root \
    $refdir/mm_ci_ref_cleaned_meanrms_computed.triplets.root \
    "Cleaned triplet module map with computed mean and rms"

compare_files run_ci/mm_ci_test_cleaned_meanrms_replaced_thr5_tol1e-10.triplets.root \
    $refdir/mm_ci_ref_cleaned_meanrms_replaced_thr5_tol1e-10.triplets.root \
    "Cleaned triplet module map with replaced mean and rms, threshold 5 and tolerance 1e-10"

compare_files run_ci/mm_ci_test_cleaned_meanrms_replaced_thr5_tol1e-10.doublets.root \
    $refdir/mm_ci_ref_cleaned_meanrms_replaced_thr5_tol1e-10.doublets.root \
    "Cleaned doublet module map with replaced mean and rms, threshold 5 and tolerance 1e-10"