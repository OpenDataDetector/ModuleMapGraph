#!/bin/bash
clear

./../build/bin/ACTSCheckMMefficiencyTriplet \
--input-dir=/sps/l2it/CommonData/event_data/ITk_ttbar_pu200_ghost/bunches/0kto1k/ \
--input-module-map=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/merged/MMtripletMerged_3hits_ptCut1GeV_woutSec_events_0kto10_woutElectron_woutOverlapSP_particleInfo.root \
--output-dir=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/merged/efficiency/ \
--output-root-name=/test.root \
--min-pt-cut=1. \
--min-nhits=3 \
--only-this-pdgID=-1 \
--maxEventId=1 \
--minEventId=0 \
-j 1 \
-n 1