ncpus=$1
if [ "$ncpus" = "" ]; then
        echo -e "run command with the number of cpus you want"
        exit
else
        echo -e "running job on" $1 "cpu"
fi
source CI/setup_cvmfs_lcg.sh
cmake -B build -S . -DACTS_BUILD_FATRAS=on -DACTS_BUILD_EXAMPLES=on -DACTS_BUILD_EXAMPLES_PYTHIA8=on -DACTS_BUILD_PLUGIN_TGEO=on -DACTS_BUILD_PLUGIN_DIGITIZATION=on -DTEST_GRAPH=off 
cmake --build build -j $ncpus
