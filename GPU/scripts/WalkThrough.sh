WalkThrough.exe \
    --gpu-nb-blocks=512 \
    --gpu-core=1 \
    --walkthrough-min-hits=4 \
    --walkthrough-weights-cut=0.01 \
    --input-dir=/sps/atlas/s/scaillou/Christophe \ #1event.walkthrough \
    --input-filename-pattern=event \
    --input-module-map=ModuleMap.90k \
    --output-dir=OUTPUT_DIR_GEN \
