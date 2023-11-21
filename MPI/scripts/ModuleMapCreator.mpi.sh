rm OUTPUT_DIR_GEN/*
mpirun -np 3 build/bin/ModuleMapCreator.mpi.exe \
    --input-dir=events.Jan \
    --input-module-map=SortedMMtripletMerged_3hits_ptCut1GeV_woutSec_events_0kto90k_woutElectron_woutOverlapSP.root \
    --output-module-map=ModuleMap.root \
    --output-dir=OUTPUT_DIR_GEN \
    --give-true-graph=True \
    --save-graph-on-disk-graphml=True \
    --save-graph-on-disk-npz=True \
    --min-pt-cut=0. \
    --min-nhits=3 \
    --phi-slice=False \
    --cut1-phi-slice=0. \
    --cut2-phi-slice=0. \
    --eta-region=False \
    --cut1-eta=0. \
    --cut2-eta=0. \
