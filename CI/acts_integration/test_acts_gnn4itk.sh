#!/usr/bin/bash

if [ -z "$ACTS_SOURCE_DIR" ]; then
    echo "Setting up ACTS environment..."
    source build_acts/this_acts_withdeps.sh
fi

dump_file=${1:-user.avallier.45819556.EXT0._000010.DumpGNNITk_v9.root}
module_map=${2:-merged_ttbar_plus_singles_mmg1.3.0_cleaned_mean_rms_replaced_thr5_tol1e-10_float}
model=${3:-gnn_v9_meanrms.onnx}
events=${4:-50}
dryrun=${5:-0}

if [ "$dryrun" = 1 ]; then
    echo "Dry run mode: The following command would be executed:"
    python $ACTS_SOURCE_DIR/Examples/Scripts/Python/gnn4itk_example.py --help
else
    python $ACTS_SOURCE_DIR/Examples/Scripts/Python/gnn4itk_example.py \
        --inputRootDump $dump_file \
        --moduleMapPath $module_map \
        --gnnModel $model \
        --events $events
fi
