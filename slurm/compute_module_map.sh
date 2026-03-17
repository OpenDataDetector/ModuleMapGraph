#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2022, 2023, 2024, 2025 COLLARD Christophe
#* copyright © 2025 VALLIER Alexis
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

batch_list_dir=$1 # folder storing the txt files listing the dump for each batch
output_dir=$2 # output directory where the Module Maps will be stored
dead_modules=${3:-""} # file listing the modules to ignore
event_veto=${4:-""} # file listing the events to ignore
ptmin=${5:-"1."} # pT min cut, default 1 GeV

for batch in $batch_list_dir/*.txt; do

    subMMtag=$(basename "$batch" .txt)
    dead_modules_tag=$(basename "$dead_modules" .txt)
    event_veto_tag=$(basename "$event_veto" .txt)
    echo $batch
    echo $subMMtag
    echo ModuleMap_$subMMtag
    echo
    sbatch -n 1 -p hpc -L sps -J ModuleMap -o "log/compute_module_map_$subMMtag$dead_modules_tag$event_veto_tag.log" -t 4:00:00 --mem 8000 -A atlas \
        ../python/module_map/compute_module_map_from_dumps.py -i $batch \
        -d ${output_dir}/${subMMtag} \
        -o ModuleMap_$subMMtag \
        -m "$dead_modules" \
        -v "$event_veto" \
        --ptmin "$ptmin" \

done < "$batch_list_dir"