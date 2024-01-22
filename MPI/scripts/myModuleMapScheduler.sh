#!/usr/bin/bash
# ModuleMapScheduler.exe \
#     --input-dir=/sps/atlas/a/avallier/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24/ttbar/acorn_data_reading_output/ \
#     --restart-from=1\
#     --end-at=1 \

#input_dir=/sps/atlas/a/avallier/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24/ttbar/acorn_data_reading_output
input_dir=/sps/atlas/a/avallier/itk/GNN4ITkTeam/acorn/run_rel24/feature_store/ttbar/
output_dir=MM_rel24_v4/
#output_dir=MM_test_6/
workdir=/sps/atlas/a/avallier/itk/GNN4ITkTeam/ModuleMapGraph

while read -r folder ; do
    slurm_log_dir=logs/
    subMMtag=$folder
    mkdir -p $output_dir/"$folder"
    sbatch -o "$slurm_log_dir"/ModuleMapCreator.mpi."$folder".log \
        $workdir/slurm/ModuleMapCreator.scheduler.slurm "$workdir" $input_dir/"$folder" $output_dir/"$folder" "$subMMtag" 
done < grid.filenames.txt
#done < grid.filenames.test.txt
#done < $input_dir/grid.filenames.txt
