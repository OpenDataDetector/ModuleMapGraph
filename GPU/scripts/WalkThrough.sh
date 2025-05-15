WalkThrough.cu.exe \
    --gpu-nb-blocks=512 \
    --gpu-core=0 \
    --walkthrough-min-hits=4 \
    --walkthrough-weights-cut=0.01 \
    --input-dir=/scratch_sas/l2it/atlas/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24_BUGGED/ttbar_uncorr/pu200/MM_uncleaned_minmax/gnn/LATENT128_LN/dump_pyg \ #/sps/atlas/s/scaillou/Christophe \ #1event.walkthrough \
    --input-filename-pattern=csv \
    --output-dir=OUTPUT_DIR_GEN \
