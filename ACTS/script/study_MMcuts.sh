#!/bin/bash

clear

/sps/l2it/crougier/GitLab/GNN4ITkTeam/l2it_acts/ACTS/build/bin/ACTSStudyModuleMapTriplet \
        --input-module-map=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/merged/MMtripletMerged_3hits_ptCut1GeV_woutSec_events_0kto90_woutElectron_woutOverlapSP_particleInfo.root \
        --output-dir=/sps/l2it/crougier/GitLab/GNN4ITkTeam/l2it_acts/ACTS/out/ \
        --output-df-name=test.txt \
        --dump-MM-in-df=False \
        --control-plot-MM=False \
        --name-info-geometry=/sps/l2it/CommonData/moduleMap/triplet/geoInfo/Modules_geo_10events.txt \
        --study-cuts-MM=True \
