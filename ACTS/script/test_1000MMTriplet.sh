#!/bin/bash

/sps/l2it/crougier/GitLab/GNN4ITkTeam/l2it_acts/ACTS/build/bin/ACTSModuleMapTriplet \
--input-dir=/sps/l2it/CommonData/event_data/ITk_ttbar_pu200_ghost/bunches/24kto25k/ \
--output-dir=/sps/l2it/crougier/GitLab/GNN4ITkTeam/l2it_acts/ACTS/out/ \
--give-cut-values=True \
--save-modlinks-tree=False \
--min-pt-cut=1. \
--min-nhits=3 \
--not-follow-electron=true \
--root-filename=MMTriplet_3hits_ptCut1GeV_woutSec_events_24kto25_woutElectron_woutOverlapSP.root \
-j 1 \
-n 1000 \
