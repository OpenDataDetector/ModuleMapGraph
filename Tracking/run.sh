rm OUTPUT_DIR_GEN/*
build/tracking.exe \
    --input-dir=events \
    --input-module-map=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/merged/MMTriplet_3hits_ptCut1GeV_woutSec_events_0kto1_woutElectron_woutOverlapSP_particleInfo.root
    --output-dir=OUTPUT_DIR_GEN \
    --give-true-graph=False \
    --save-graph-on-disk=True \
    --min-pt-cut=0.5 \
    --min-nhits=3 \
    --phi-slice=False \
    --cut1-phi-slice=0. \
    --cut2-phi-slice=0. \
    --eta-region=False \
    --cut1-eta=0. \
    --cut2-eta=0. \
