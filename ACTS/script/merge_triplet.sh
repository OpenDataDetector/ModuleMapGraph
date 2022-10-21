#!/bin/bash
clear


for ((i = 25 ; i < 91 ; i++)); do

    #if (( $i == 2 ))
    #then
    #    output=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/merged/MMtripletMerged_3hits_ptCut1GeV_woutSec_events_0kto${i}_woutElectron_woutOverlapSP_particleInfo.root
    #    input1=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/MMTriplet_3hits_ptCut1GeV_woutSec_events_0kto1_woutElectron_woutOverlapSP_particleInfo.root
    #    input2=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/MMTriplet_3hits_ptCut1GeV_woutSec_events_1kto2_woutElectron_woutOverlapSP_particleInfo.root
    #else
    #output=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/merged/MMtripletMerged_3hits_ptCut1GeV_woutSec_events_0kto${i}_woutElectron_woutOverlapSP_particleInfo.root
    #    input1=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/merged/MMtripletMerged_3hits_ptCut1GeV_woutSec_events_0kto$(($i-1))_woutElectron_woutOverlapSP_particleInfo.root
    input2=/sps/l2it/crougier/testing_zone/GNN/ModuleMapTriplet_particleInformation/MMTriplet_3hits_ptCut1GeV_woutSec_events_$(($i-1))kto$(($i))_woutElectron_woutOverlapSP_particleInfo.root

    #fi
    echo "${input2}"
    #/sps/l2it/crougier/GitLab/GNN4ITkTeam/l2it_acts/ACTS/build/bin/ActsMergeModuleMapTriplet ${output} ${input1} ${input2}
done
