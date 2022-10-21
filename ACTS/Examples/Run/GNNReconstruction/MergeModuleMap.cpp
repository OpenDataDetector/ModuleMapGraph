// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/ModuleMap.hpp"
#include "TFile.h"
#include <iostream>
#include <vector>
#include <string>
#include <filesystem>

using namespace ActsExamples;

int main(int argc, char* argv[]) {

    if(argc<4){
        throw std::invalid_argument("Usage : "+std::string(argv[0])+"<target.root> <modulemap1.root> <modulemap2.root> [ {...} modulemapN.root]");
    }

    std::string ftarget = argv[1];
    std::vector<std::string> inputfiles;

    namespace fs = std::filesystem;
    fs::path file{ ftarget.c_str() };
    if (fs::exists(file)){
        std::invalid_argument("Error : file "+ftarget+" already exists, cannot use it as merge target.");
    }

    for(int i(2); i<argc; ++i){
        file = argv[i];
        if (!fs::exists(file)){
            std::invalid_argument("Error : file "+std::string(argv[i])+" do not exist, cannot use it as merge input.");
        }
        inputfiles.push_back( argv[i] );
    }

    std::cout<<"Target file : "<<ftarget<<std::endl;
    std::cout<<"Files to be merged : "<<std::endl;
    for(const std::string& f : inputfiles) {
        std::cout<<f<<std::endl;
    }

    std::cout<<"Proceed merging..."<<std::endl;

    ModuleMap mmtarget;

    for(const std::string& fname : inputfiles) {
        TFile f(fname.c_str());

        ModuleMap* mminput(nullptr);
        mminput = (ModuleMap*) f.Get("ModuleMap");

        if(mminput==nullptr){
            throw std::runtime_error("Cannot retrieve module map from file "+fname+", aborting.");    
        }

        mmtarget.Merge(*mminput);
        f.Close();
    }

    TFile fout(ftarget.c_str(),"create");
    fout.cd();
    fout.WriteObject(&mmtarget,"ModuleMap");
    fout.Close();

    return 0;
}