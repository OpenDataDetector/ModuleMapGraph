// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/ModuleMapUtil.hpp"
#include "ActsExamples/Io/GraphCreator/ModuleMap.hpp"
#include "TFile.h"
#include <iostream>

using namespace ActsExamples;

int main(int argc, char* argv[]) {

    if(argc<3||argc>4){
        throw std::invalid_argument("Usage : "+std::string(argv[0])+"<modulemap1.root> <modulemap2.root> [eps=1e-10]");
    }

    const double eps = (argc==4)? std::atof(argv[3]) : 1e-10;

    TFile f1(argv[1]);
    TFile f2(argv[2]);

    ModuleMap* mm1 = (ModuleMap*) f1.Get("ModuleMap");
    ModuleMap* mm2 = (ModuleMap*) f2.Get("ModuleMap");

    if(mm1==nullptr){
        throw std::runtime_error("Cannot retrieve module map from file "+std::string(argv[1]));    
    }
    if(mm2==nullptr){
        throw std::runtime_error("Cannot retrieve module map from file "+std::string(argv[2]));    
    }

    if( moduleMapDiff(*mm1,*mm2,eps) ){
        std::cout<<"Module maps in "<<argv[1]<<" and "<<argv[2]<<" are different"<<std::endl;
    }
    else{
        std::cout<<"Module maps in "<<argv[1]<<" and "<<argv[2]<<" are equal"<<std::endl;
    }

    f1.Close();
    f2.Close();

    return 0;
}