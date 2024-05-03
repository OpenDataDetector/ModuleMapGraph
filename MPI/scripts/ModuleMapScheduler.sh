#!/usr/bin/bash

input_dir=$1  # main directory where csv files are stored
batch_list=$2 # file listing the subfolders containing the csv (those subfolders whould be in input_dir)
output_dir=$3 # output directory where the Module Maps will be stored
drsel=${4:--1} # if we want to filter on dr

#workdir=/sps/atlas/a/avallier/itk/GNN4ITkTeam/ModuleMapGraph
workdir=${Tracking_path}

while read -r folder ; do
    slurm_log_dir=logs/
    subMMtag=${folder////_} # replace all '/' by "_" for the MM tag
    mkdir -p $output_dir/"$folder"
    
    sbatch -o "$slurm_log_dir"/ModuleMapCreator.mpi."$folder".log \
        $workdir/slurm/ModuleMapCreator.scheduler.slurm "$workdir" $input_dir/"$folder" $output_dir/"$folder" "$subMMtag" "$drsel"
done < "$batch_list"
#done < grid.filenames.txt