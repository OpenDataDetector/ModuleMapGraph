/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022-2025 COLLARD Christophe
 * copyright © 2025 VALLIER Alexis
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#include "TTree_dump.hpp"

TTree_dump::TTree_dump(TTree* t){

    if(t==nullptr){
        std::cout<<"Error : trying to make a TTree_dump object with a null TTree!"<<std::endl;
        exit(1);
    }

    tree = t;

    event_number=0;

    // Particles
    nPartEVT=0;
    subevent=0;
    barcode=0;
    pt=0;
    eta=0;
    pdg_id=0;
    vx=0;
    vy=0;
    vz=0;

    // Space points
    nSP=0;
    SPCL1_index=0;
    SPCL2_index=0;

    // Clusters
    nCL=0;
    CLindex=0;
    CLhardware=0;
    CLbarrel_endcap=0;
    CLparticleLink_barcode=0;

}


TTree_dump::~TTree_dump(){
    delete subevent;
    delete barcode;
    delete pt;
    delete eta;
    delete pdg_id;
    delete vx;
    delete vy;
    delete vz;

    delete SPCL1_index;
    delete SPCL2_index;

    delete CLindex;
    CLhardware->clear();
    delete CLbarrel_endcap;

    for(auto barcodes : *CLparticleLink_barcode){
        barcodes.clear();
    }
    delete CLparticleLink_barcode;
}


void TTree_dump::GetEntry(Long64_t entry){
    if(tree){
        tree->GetEntry(entry);
    }
    else{
        std::cout<<"Warning : trying to get an entry in null tree of TTree_dump object"<<std::endl;
    }
}


void TTree_dump::Init(){
    if(!tree) return;

    // Activate only needed branches
    // -----------------------------
    tree->SetBranchStatus("*",false);

    // Particles
    tree->SetBranchStatus("nPartEVT",true);
    tree->SetBranchStatus("Part_event_number",true);
    tree->SetBranchStatus("Part_barcode",true);
    tree->SetBranchStatus("Part_pt",true);
    tree->SetBranchStatus("Part_eta",true);
    tree->SetBranchStatus("Part_pdg_id",true);
    tree->SetBranchStatus("Part_vx",true);
    tree->SetBranchStatus("Part_vy",true);
    tree->SetBranchStatus("Part_vz",true);

    // SP
    tree->SetBranchStatus("nSP",true);
    tree->SetBranchStatus("SPCL1_index",true);
    tree->SetBranchStatus("SPCL2_index",true);

    // CL
    tree->SetBranchStatus("nCL",true);
    tree->SetBranchStatus("CLindex",true);
    tree->SetBranchStatus("CLhardware",true);
    tree->SetBranchStatus("CLbarrel_endcap",true);
    tree->SetBranchStatus("CLparticleLink_barcode",true);
    
    // Checking first the max of particles per event
    // ---------------------------------------------
    tree->SetBranchAddress("nPartEVT",&nPartEVT);
    tree->SetBranchAddress("nCL",&nCL);
    tree->SetBranchAddress("nSP",&nSP);
    int max_size_part=0;
    int max_size_cl=0;
    int max_size_sp=0;

    for(int i(0); i<tree->GetEntries(); ++i){
        tree->GetEntry(i);
        if(max_size_part<nPartEVT) max_size_part = nPartEVT;
        if(max_size_cl<nCL) max_size_cl = nCL;
        if(max_size_sp<nSP) max_size_sp = nSP;
    }

    // Finalize remaining branches setup
    // ---------------------------------
    subevent = new int[max_size_part];
    barcode = new int[max_size_part];
    pt = new float[max_size_part];
    eta = new float[max_size_part];
    pdg_id = new int[max_size_part];
    vx = new float[max_size_part];
    vy = new float[max_size_part];
    vz = new float[max_size_part];

    SPCL1_index = new int[max_size_sp];
    SPCL2_index = new int[max_size_sp];

    CLindex = new int[max_size_cl];
    CLhardware = new std::vector<std::string>;
    CLbarrel_endcap = new int[max_size_cl];
    CLparticleLink_barcode = new std::vector<std::vector<int>>;
    
    tree->SetBranchAddress("Part_event_number",subevent);
    tree->SetBranchAddress("Part_barcode",barcode);
    tree->SetBranchAddress("Part_pt",pt);
    tree->SetBranchAddress("Part_eta",eta);
    tree->SetBranchAddress("Part_eta",pdg_id);
    tree->SetBranchAddress("Part_vx",vx);
    tree->SetBranchAddress("Part_vy",vy);
    tree->SetBranchAddress("Part_vz",vz);

    tree->SetBranchAddress("SPCL1_index",SPCL1_index);
    tree->SetBranchAddress("SPCL2_index",SPCL2_index);

    tree->SetBranchAddress("CLindex",&CLindex);
    tree->SetBranchAddress("CLhardware",&CLhardware);
    tree->SetBranchAddress("CLbarrel_endcap",CLbarrel_endcap);
    tree->SetBranchAddress("CLparticleLink_barcode",&CLparticleLink_barcode);
}