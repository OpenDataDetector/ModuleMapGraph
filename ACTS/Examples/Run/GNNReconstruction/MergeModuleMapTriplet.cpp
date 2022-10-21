// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/ModuleMapTriplet.hpp"
#include "ActsExamples/Io/GraphCreator/GraphCreationOptions.hpp"

#include <iostream>
#include <vector>
#include <string>
#include <filesystem>

using namespace ActsExamples;

int main(int argc, char* argv[]) {

    if(argc<4){
        throw std::invalid_argument("Usage : "+std::string(argv[0])+"<target.root> <modulemap1.root> <modulemap2.root> [ {...} modulemapN.root]");
    }

    //std::string ftarget = argv[1];
    std::vector<std::string> inputfiles;
    std::vector<std::string> inputftarget;

    namespace fs = std::filesystem;
    bool io = false;
    int numFile = 0;
    for(int i(1); i<argc; ++i){
        //std::cout<<argv[i]<<std::endl;
        fs::path file = argv[i];
        if (file == "input"){
            io=true;
            continue;
        }
        if (io){
            inputftarget.push_back( argv[i] );
            //std::cout<<"Add to target"<<std::endl;
        }
        else{
            if (!fs::exists(file)){
                std::invalid_argument("Error : file "+std::string(argv[i])+" do not exist, cannot use it as merge input.");
            }
            inputfiles.push_back( argv[i] );
            //std::cout<<"Add to input"<<std::endl;
            numFile++;
        }
        
    }


    
    ActsExamples::ModuleMapTriplet mmtarget;
    mmtarget.readTTree(inputfiles[0].c_str());
    std::cout<<"Number of module connections in module map: "<<mmtarget.Map().size()<<std::endl;

    
    for(int i = 1; i<numFile; i++) {
        
        std::string fname = inputfiles[i];
        std::string ftarget = inputftarget[0];
        std::cout<<"Files to be merged :\n"
                 <<inputfiles[0]<<"\n"
                 <<fname
                 <<"\n  -> Into target file : "<<ftarget<<std::endl;
        

        ModuleMapTriplet mminput;
        mminput.readTTree(fname.c_str());
        if(mminput.Map().size()==0){
            throw std::runtime_error("Cannot retrieve module map from file "+fname+", aborting.");    
        }
        std::cout<<"\nThere are "<<mmtarget.Map().size()<<" connections in the original MM."<<std::endl;
        std::cout<<"There are "<<mminput.Map().size()<<" connections in the MM to be merged with."<<std::endl;
        std::cout<<"Proceed merging..."<<std::endl;
        mmtarget.Merge(mminput);

        std::cout<<"-> There are "<<mmtarget.Map().size()<<" connections in the merged MM."<<std::endl;
    
        mmtarget.writeTTree(ftarget.c_str(),"");
    }

    return 0;
}