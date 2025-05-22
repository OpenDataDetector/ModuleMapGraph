GraphBuilder.exe \
    --input-dir=$MMG_path/CI/events/events$year-1 \
    --input-filename-pattern=ttbar_uncorr_pu200_v5_event \
    --input-module-map=$MMG_path/CI/MM$year/ModuleMap \
    --strip-hit-pair=False \
    --output-dir=$MMG_path/log \
    --give-true-graph=True \
    --save-graph-on-disk-graphml=True \
    --save-graph-on-disk-npz=True \
    --save-graph-on-disk-pyg=True \
    --save-graph-on-disk-csv=True \
    --min-pt-cut=1 \
    --min-nhits=3

