#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2022-2025 COLLARD Christophe
#* copyright © 2025 VALLIER Alexis
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

batch_list_dir=$1 # folder storing the txt files listing the dump for each batch
output_dir=$2 # output directory where the Module Maps will be stored
event_veto=${3:-""} # event listing the events to ignore

for batch in $batch_list_dir/*.txt; do

    subMMtag=$(basename "$batch" .txt)

    echo $batch
    echo $subMMtag
    echo ModuleMap_$subMMtag
    echo
    sbatch -n 1 -p hpc -L sps -J ModuleMap -o log/compute_module_map_$subMMtag.log -t 4:00:00 --mem 8000 -A atlas \
        ../python/module_map/compute_module_map_from_dumps.py -i $batch \
        -d $output_dir \
        -o ModuleMap_$subMMtag \
        -v "$event_veto" \

done < "$batch_list_dir"