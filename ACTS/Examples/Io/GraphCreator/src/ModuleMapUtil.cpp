// This file is part of the Acts project.
//
// Copyright (C) 2017-2018 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/ModuleMapUtil.hpp"
#include <cmath>
#include <iostream>

using namespace ActsExamples;

// ==========================
// Number comparison wrappers
// ==========================
bool ActsExamples::areDiffInt(const unsigned int& i1, const unsigned int& i2, const std::string& msg)
{
    if( i1 != i2 ){
        std::cout<<msg<<" are different."<<std::endl;
        return true;
    }
    return false;
}

bool ActsExamples::areDiffDouble(const double& f1, const double& f2, const double& eps, const std::string& msg)
{
    if( fabs(f1-f2) > eps ){
        std::cout<<msg<<" are different:"<<f1<<" "<<f2<<" [ Absolute diff larger than "<<eps<<" ]"<<std::endl;
        return true;
    }
    return false;
}

// ================================================================
// Check if two module maps are different: return true if different
// ================================================================
bool ActsExamples::moduleMapDiff(const ModuleMap& mm1, const ModuleMap& mm2, const double& eps)
{
    // Check first if the sizes are equals
    if( mm1.Map().size() != mm2.Map().size() ){
        //std::cout<<"Module maps does not have the same sizes!"<<std::endl;
        std::cout<<"Module maps does not have the same sizes: "<<mm1.Map().size()<<" and "<<mm2.Map().size()<<std::endl;
        return true;
    }

    // Loop on first module map and check if there is a corresponding <Module1,Module2> pair in second map
    for(const auto& mm1entry : mm1.Map()){

        // Check if in the second module map we have the same <Module1,Module2> pair
        std::pair<int long, int long> modLink1 = mm1entry.first;
        if( mm2.Map().find(modLink1) != mm2.Map().end() ){
            if(areDiffInt(mm1entry.second.occurence, mm2.Map().at(modLink1).occurence,"Occurences")) return true;
            if(areDiffDouble(mm1entry.second.z0max, mm2.Map().at(modLink1).z0max,eps,"z0max")) return true;
            if(areDiffDouble(mm1entry.second.z0min, mm2.Map().at(modLink1).z0min,eps,"z0min")) return true;
            if(areDiffDouble(mm1entry.second.dphimax, mm2.Map().at(modLink1).dphimax,eps,"dphimax")) return true;
            if(areDiffDouble(mm1entry.second.dphimin, mm2.Map().at(modLink1).dphimin,eps,"dphimin")) return true;
            if(areDiffDouble(mm1entry.second.phiSlopemax, mm2.Map().at(modLink1).phiSlopemax,eps,"phiSlopmax")) return true;
            if(areDiffDouble(mm1entry.second.phiSlopemin, mm2.Map().at(modLink1).phiSlopemin,eps,"phiSlopemin")) return true;
            if(areDiffDouble(mm1entry.second.detamax, mm2.Map().at(modLink1).detamax,eps,"detamax")) return true;
            if(areDiffDouble(mm1entry.second.detamin, mm2.Map().at(modLink1).detamin,eps,"detamin")) return true;
        }
        else{
            std::cout<<"Module connection <"<<modLink1.first<<","<<modLink1.second<<"> absent in second module map"<<std::endl;
            for(const auto& mm2entry : mm2.Map()){
                std::pair<int long, int long> modLink2 = mm2entry.first;
                if( mm1.Map().find(modLink2) == mm1.Map().end() ){
                    std::cout<<"Module connection <"<<modLink2.first<<","<<modLink2.second<<"> absent in first module map"<<std::endl;
                }
            }
            return true;
        }            
    }

    return false;
}