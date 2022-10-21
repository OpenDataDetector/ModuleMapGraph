#include "ActsExamples/Io/GraphCreator/ModuleMap.hpp"

#include <iostream>
#include <cmath>

using namespace ActsExamples;

// ---------------------------------------------------------------
// Insert a module pair in the module map, if not already existing
// ---------------------------------------------------------------
bool ModuleMap::Insert(const int long& mod1, const int long& mod2, const ModulePair& modPair)
{
    std::pair<int long, int long> modLink = std::make_pair(mod1,mod2);

    if( m_ModMap.find(modLink) != m_ModMap.end() ){
        std::cout<<"Error : you cannot insert the module pair <"<<mod1<<","<<mod2<<">"<<", it already exists in the Module Map."<<std::endl;
        return false;
    }
    else{
        m_ModMap[ modLink ] = modPair;
        return true;
    }
}

// -----------------------------------------------------------------------------
// Insert a module link occurence in the module map and adapt the cuts if needed
// -----------------------------------------------------------------------------
bool ModuleMap::AddLinkOccurence(const int long& mod1, const int long& mod2, 
                       const float& z0, const float& dphi, const float& phiSlope, const float& deta)
{
    if( isnan(z0) ){
        std::cout<<"Error : z0 Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(dphi) ){
        std::cout<<"Error : dphi Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(phiSlope) ){
        std::cout<<"Error : phiSlope Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(deta) ){
        std::cout<<"Error : deta Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(z0) ){
        std::cout<<"Error : z0 is infinite , you cannot add the link to the module map. "<<z0<<std::endl;
        return false;
    }
    if( isinf(dphi) ){
        std::cout<<"Error : dphi is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(phiSlope) ){
        std::cout<<"Error : phiSlope is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(deta) ){
        std::cout<<"Error : deta is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    
    std::pair<int long, int long> modLink = std::make_pair(mod1,mod2);

    if( m_ModMap.find(modLink) != m_ModMap.end() ){
        m_ModMap.at(modLink).occurence++;

        if( m_ModMap.at(modLink).dphimax < dphi ) m_ModMap.at(modLink).dphimax = dphi;
        if( m_ModMap.at(modLink).dphimin > dphi ) m_ModMap.at(modLink).dphimin = dphi;
        
        if( m_ModMap.at(modLink).phiSlopemax < phiSlope ) m_ModMap.at(modLink).phiSlopemax = phiSlope;
        if( m_ModMap.at(modLink).phiSlopemin > phiSlope ) m_ModMap.at(modLink).phiSlopemin = phiSlope;
        
        if( m_ModMap.at(modLink).z0max < z0 ) m_ModMap.at(modLink).z0max = z0;
        if( m_ModMap.at(modLink).z0min > z0 ) m_ModMap.at(modLink).z0min = z0; 
          
        if( m_ModMap.at(modLink).detamax < deta ) m_ModMap.at(modLink).detamax = deta;
        if( m_ModMap.at(modLink).detamin > deta ) m_ModMap.at(modLink).detamin = deta;
    }
    else{
        m_ModMap[ modLink ].occurence = 1;
        m_ModMap[ modLink ].z0max = z0;
        m_ModMap[ modLink ].z0min = z0;
        m_ModMap[ modLink ].dphimax = dphi;
        m_ModMap[ modLink ].dphimin = dphi;
        m_ModMap[ modLink ].phiSlopemax = phiSlope;
        m_ModMap[ modLink ].phiSlopemin = phiSlope;
        m_ModMap[ modLink ].detamax = deta;
        m_ModMap[ modLink ].detamin = deta;
    }

    return true;
}

// ------------------------------------------------------------
// Test if a module pair is already contained in the module map
// ------------------------------------------------------------
bool ModuleMap::Contains(const int long& mod1, const int long& mod2)
{
    std::pair<int long, int long> modLink = std::make_pair(mod1,mod2);

    if( m_ModMap.find(modLink) != m_ModMap.end() ){
        return true;
    }
    else{
        return false;
    }
}

// ---------------------------------------------------------------------------
// Getter for the std::map< std::pair<'ModuleID','ModuleID'> , ModulePair >
// ---------------------------------------------------------------------------
const ModulePair& ModuleMap::At(const int long& mod1, const int long& mod2) const
{
    std::pair<int long, int long> modLink = std::make_pair(mod1,mod2);

    return m_ModMap.at(modLink);
}

// --------------------------------
// Merge a module map with this one
// --------------------------------
void ModuleMap::Merge(const ModuleMap& mm)
{
    // Loop on all entries of the module map in input
    for(const auto& mmentry : mm.Map()){

        std::pair<int long, int long> modLink = mmentry.first;

        if( m_ModMap.find(modLink) != m_ModMap.end() ){
            // Module link already exists in initial module map : add occurences & update min/max
            m_ModMap.at(modLink).occurence += mmentry.second.occurence;

            if( m_ModMap.at(modLink).dphimax < mmentry.second.dphimax ) m_ModMap.at(modLink).dphimax = mmentry.second.dphimax;
            if( m_ModMap.at(modLink).dphimin > mmentry.second.dphimin ) m_ModMap.at(modLink).dphimin = mmentry.second.dphimin;
            
            if( m_ModMap.at(modLink).phiSlopemax < mmentry.second.phiSlopemax ) m_ModMap.at(modLink).phiSlopemax = mmentry.second.phiSlopemax;
            if( m_ModMap.at(modLink).phiSlopemin > mmentry.second.phiSlopemin ) m_ModMap.at(modLink).phiSlopemin = mmentry.second.phiSlopemin;
            
            if( m_ModMap.at(modLink).z0max < mmentry.second.z0max ) m_ModMap.at(modLink).z0max = mmentry.second.z0max;
            if( m_ModMap.at(modLink).z0min > mmentry.second.z0min ) m_ModMap.at(modLink).z0min = mmentry.second.z0min; 
            
            if( m_ModMap.at(modLink).detamax < mmentry.second.detamax ) m_ModMap.at(modLink).detamax = mmentry.second.detamax;
            if( m_ModMap.at(modLink).detamin > mmentry.second.detamin ) m_ModMap.at(modLink).detamin = mmentry.second.detamin;
        }
        else{
            // Module link already does not exist in initial module map: simple insertion
            m_ModMap[ modLink ].occurence = mmentry.second.occurence;
            m_ModMap[ modLink ].z0max = mmentry.second.z0max;
            m_ModMap[ modLink ].z0min = mmentry.second.z0min;
            m_ModMap[ modLink ].dphimax = mmentry.second.dphimax;
            m_ModMap[ modLink ].dphimin = mmentry.second.dphimin;
            m_ModMap[ modLink ].phiSlopemax = mmentry.second.phiSlopemax;
            m_ModMap[ modLink ].phiSlopemin = mmentry.second.phiSlopemin;
            m_ModMap[ modLink ].detamax = mmentry.second.detamax;
            m_ModMap[ modLink ].detamin = mmentry.second.detamin;
        }

    }
}