#!/bin/bash

../build/bin/ACTSGraphConstructorModuleTriplet \
    --input-dir=/sps/l2it/CommonData/event_data/ITk_ttbar_pu200_ghost/bunches/0kto1k/ \
    --input-module-map=/sps/l2it/CommonData/moduleMap/triplet/sortedMMs/SortedMMtripletMerged_3hits_ptCut1GeV_woutSec_events_0kto90k_woutElectron_woutOverlapSP.root \
    --output-dir=/sps/l2it/crougier/GitLab/l2it_acts/ACTS/test/ \
    --give-true-graph=True \
    --save-graph-on-disk=False \
    --min-pt-cut=1.0 \
    --min-nhits=3 \
    --phi-slice=False \
    --cut1-phi-slice=0. \
    --cut2-phi-slice=0. \
    --eta-region=False \
    --cut1-eta=0. \
    --cut2-eta=0. \
    -n 1