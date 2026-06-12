#!/usr/bin/env bash
HITS_DIR=/eos/project/n/ngt2-4/data/ColliderML-Release-1/data/ttbar_pu200_tracker_hits \
PARTS_DIR=/eos/project/n/ngt2-4/data/ColliderML-Release-1/data/ttbar_pu200_particles \
NJOBS=15 \
    "$(dirname "${BASH_SOURCE[0]}")/scripts/run_colliderml_local.sh" \
    100 \
    ./mm_colliderml_test \
    colliderml_test_true_mm \
    -- \
    --use-true-measurements \
    --dataset-split-csv /eos/project/n/ngt2-4/acorn_reading/colliderml-true/dataset_split.csv \
    --dataset trainset
