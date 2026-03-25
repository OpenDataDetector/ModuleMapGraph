#!/usr/bin/bash

python gnn4itk_example.py --inputRootDump /pbs/home/a/avallier/new_itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24/tmp/user.avallier.45819556.EXT0._000010.DumpGNNITk_v9.root \
    --moduleMapPath merged_ttbar_plus_singles_mmg1.3.0_cleaned_mean_rms_replaced_thr5_tol1e-10 \
    --gnnModel best--val_loss=0.003805-epoch=397.pt
