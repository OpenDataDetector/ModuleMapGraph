#include "ActsExamples/Io/GraphCreator/ModuleMapTriplet.hpp"
#include "ActsExamples/Io/GraphCreator/EdgeFeatureUtil.hpp"
#include "ActsExamples/Utilities/Paths.hpp"

#include <iostream>
#include <cmath>
#include <TFile.h>
#include <TTree.h>
#include <vector>


using namespace ActsExamples;


// -----------------------------------------------------------------------------
// Insert a module link occurence in the module map and adapt the cuts if needed
// -----------------------------------------------------------------------------
bool ModuleMapTriplet::AddTripletOccurence(const int long& mod1, const int long& mod2, const int long& mod3,
                                    const double& z0_12, const double& dphi_12, const double& phiSlope_12, const double& deta_12,
                                    const double& z0_23, const double& dphi_23, const double& phiSlope_23, const double& deta_23,
                                    const double& diff_dzdr, const double& diff_dydx,
                                    const int event_id, const int long particle_id, const int subevent, const int barcode,
                                    const int N_SP, const int pdgID, const float eta, const float phi, const float pT,
                                    const float v_x, const float v_y, const float v_z)
{
    
    if( isnan(z0_12) || isnan(z0_23)){
        std::cout<<"Error : z0 Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(dphi_12) || isnan(dphi_23)){
        std::cout<<"Error : dphi Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(phiSlope_12) || isnan(phiSlope_23) ){
        std::cout<<"Error : phiSlope Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(deta_12) || isnan(deta_23) ){
        std::cout<<"Error : deta Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isnan(diff_dydx)){
        std::cout<<"Error : diff_dydx Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isnan(diff_dzdr)){
        std::cout<<"Error : diff_dzdr Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(z0_12) || isinf(z0_23) ){
        std::cout<<"Error : z0 is infinite , you cannot add the link to the module map. "<<std::endl;
        return false;
    }
    if( isinf(dphi_12) || isinf(dphi_23)){
        std::cout<<"Error : dphi is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(phiSlope_12) || isinf(phiSlope_23)){
        std::cout<<"Error : phiSlope is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(deta_12) || isinf(deta_23) ){
        std::cout<<"Error : deta is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(diff_dzdr) ){
        std::cout<<"Error : diff_dzdr is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(diff_dydx)){
        std::cout<<"Error : diff_dydx is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    
    std::vector<int long> modTriple{mod1,mod2,mod3};

    if( m_ModMap.find(modTriple) != m_ModMap.end() ){


        //bool newParticle = true;

        int long size_array = m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.event_id.size();
        /*
        for (int i = 0; i < size_array; i++){
            
            if( m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.eta[i] == eta &&
            m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.pT[i] == pT &&
            m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_x[i] == v_x &&
            m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_y[i] == v_y &&
            m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_z[i] == v_z &&
            m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.pdgID[i] == pdgID ){
                newParticle = false;
                //std::cout<<"PU OVERLAY"<<std::endl;
                break;
            }
        }
        */

        //if (newParticle){
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.event_id.push_back(event_id);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.particle_id.push_back(particle_id);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.subevent.push_back(subevent);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.barcode.push_back(barcode);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.N_SP.push_back(N_SP);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.pdgID.push_back(pdgID);

        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.eta.push_back(eta);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.phi.push_back(phi);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.pT.push_back(pT);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_x.push_back(v_x);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_y.push_back(v_y);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_z.push_back(v_z);


        std::pair<double, double> z0s = {z0_12, z0_23};
        std::pair<double, double> dphis = {dphi_12, dphi_23};
        std::pair<double, double> phiSlopes = {phiSlope_12, phiSlope_23};
        std::pair<double, double> detas = {deta_12, deta_23};

        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_z0.push_back(z0s);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_dphi.push_back(dphis);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_phiSlope.push_back(phiSlopes);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_deta.push_back(detas);

        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_diff_dzdr.push_back(diff_dzdr);
        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_diff_dxdy.push_back(diff_dydx);
        //}



        m_ModMap.at(modTriple).occurence++;


        //std::cout<<"occurence = "<<m_ModMap.at(modTriple).occurence<<" / size = "<<m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.event_id.size()<<std::endl;

        if( m_ModMap.at(modTriple).dphimax_12 < dphi_12 ) m_ModMap.at(modTriple).dphimax_12 = dphi_12;
        if( m_ModMap.at(modTriple).dphimin_12 > dphi_12 ) m_ModMap.at(modTriple).dphimin_12 = dphi_12;
        
        if( m_ModMap.at(modTriple).phiSlopemax_12 < phiSlope_12 ) m_ModMap.at(modTriple).phiSlopemax_12 = phiSlope_12;
        if( m_ModMap.at(modTriple).phiSlopemin_12 > phiSlope_12 ) m_ModMap.at(modTriple).phiSlopemin_12 = phiSlope_12;
        
        if( m_ModMap.at(modTriple).z0max_12 < z0_12 ) m_ModMap.at(modTriple).z0max_12 = z0_12;
        if( m_ModMap.at(modTriple).z0min_12 > z0_12 ) m_ModMap.at(modTriple).z0min_12 = z0_12; 
          
        if( m_ModMap.at(modTriple).detamax_12 < deta_12 ) m_ModMap.at(modTriple).detamax_12 = deta_12;
        if( m_ModMap.at(modTriple).detamin_12 > deta_12 ) m_ModMap.at(modTriple).detamin_12 = deta_12;

        if( m_ModMap.at(modTriple).dphimax_23 < dphi_23 ) m_ModMap.at(modTriple).dphimax_23 = dphi_23;
        if( m_ModMap.at(modTriple).dphimin_23 > dphi_23 ) m_ModMap.at(modTriple).dphimin_23 = dphi_23;
        
        if( m_ModMap.at(modTriple).phiSlopemax_23 < phiSlope_23 ) m_ModMap.at(modTriple).phiSlopemax_23 = phiSlope_23;
        if( m_ModMap.at(modTriple).phiSlopemin_23 > phiSlope_23 ) m_ModMap.at(modTriple).phiSlopemin_23 = phiSlope_23;
        
        if( m_ModMap.at(modTriple).z0max_23 < z0_23 ) m_ModMap.at(modTriple).z0max_23 = z0_23;
        if( m_ModMap.at(modTriple).z0min_23 > z0_23 ) m_ModMap.at(modTriple).z0min_23 = z0_23; 
          
        if( m_ModMap.at(modTriple).detamax_23 < deta_23 ) m_ModMap.at(modTriple).detamax_23 = deta_23;
        if( m_ModMap.at(modTriple).detamin_23 > deta_23 ) m_ModMap.at(modTriple).detamin_23 = deta_23;

        if( m_ModMap.at(modTriple).diff_dzdr_max < diff_dzdr ) m_ModMap.at(modTriple).diff_dzdr_max = diff_dzdr;
        if( m_ModMap.at(modTriple).diff_dzdr_min > diff_dzdr ) m_ModMap.at(modTriple).diff_dzdr_min = diff_dzdr;

        if( m_ModMap.at(modTriple).diff_dydx_max < diff_dydx ) m_ModMap.at(modTriple).diff_dydx_max = diff_dydx;
        if( m_ModMap.at(modTriple).diff_dydx_min > diff_dydx ) m_ModMap.at(modTriple).diff_dydx_min = diff_dydx;
        
    }
    else{
        //std::cout<<"coucou 1"<<std::endl;
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.event_id.push_back(event_id);
        //std::cout<<"coucou 3"<<std::endl;

        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.particle_id.push_back(particle_id);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.subevent.push_back(subevent);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.barcode.push_back(barcode);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.N_SP.push_back(N_SP);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.pdgID.push_back(pdgID);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.eta.push_back(eta);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.phi.push_back(phi);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.pT.push_back(pT);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.v_x.push_back(v_x);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.v_y.push_back(v_y);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.v_z.push_back(v_z);

        std::pair<double, double> z0s = {z0_12, z0_23};
        std::pair<double, double> dphis = {dphi_12, dphi_23};
        std::pair<double, double> phiSlopes = {phiSlope_12, phiSlope_23};
        std::pair<double, double> detas = {deta_12, deta_23};

        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_z0.push_back(z0s);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_dphi.push_back(dphis);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_phiSlope.push_back(phiSlopes);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_deta.push_back(detas);

        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_diff_dzdr.push_back(diff_dzdr);
        m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_diff_dxdy.push_back(diff_dydx);


        m_ModMap[ modTriple ].occurence = 1;
        
        m_ModMap[ modTriple ].z0max_12 = z0_12;
        m_ModMap[ modTriple ].z0min_12 = z0_12;
        m_ModMap[ modTriple ].dphimax_12 = dphi_12;
        m_ModMap[ modTriple ].dphimin_12 = dphi_12;
        m_ModMap[ modTriple ].phiSlopemax_12 = phiSlope_12;
        m_ModMap[ modTriple ].phiSlopemin_12 = phiSlope_12;
        m_ModMap[ modTriple ].detamax_12 = deta_12;
        m_ModMap[ modTriple ].detamin_12 = deta_12;

        m_ModMap[ modTriple ].z0max_23 = z0_23;
        m_ModMap[ modTriple ].z0min_23 = z0_23;
        m_ModMap[ modTriple ].dphimax_23 = dphi_23;
        m_ModMap[ modTriple ].dphimin_23 = dphi_23;
        m_ModMap[ modTriple ].phiSlopemax_23 = phiSlope_23;
        m_ModMap[ modTriple ].phiSlopemin_23 = phiSlope_23;
        m_ModMap[ modTriple ].detamax_23 = deta_23;
        m_ModMap[ modTriple ].detamin_23 = deta_23;
        
        m_ModMap[ modTriple ].diff_dzdr_max = diff_dzdr;
        m_ModMap[ modTriple ].diff_dzdr_min = diff_dzdr;

        m_ModMap[ modTriple ].diff_dydx_max = diff_dydx;
        m_ModMap[ modTriple ].diff_dydx_min = diff_dydx;
        
    }
    
    return true;
}



// ---------------------------------------------------------------------------
// Getter for the std::map< std::pair<'ModuleID','ModuleID'> , ModulePair >
// ---------------------------------------------------------------------------
const ModuleTriplet& ModuleMapTriplet::At(const int long& mod1, const int long& mod2, const int long& mod3) const
{
    std::vector<int long> modTriple{mod1,mod2,mod3};

    return m_ModMap.at(modTriple);
}



// ------------------------------------------------------------
// Test if a module pair is already contained in the module map
// ------------------------------------------------------------
bool ModuleMapTriplet::Contains(const int long& mod1, const int long& mod2, const int long& mod3)
{
    std::vector<int long> modTriple{mod1,mod2,mod3};

    if( m_ModMap.find(modTriple) != m_ModMap.end() ){
        return true;
    }
    else{
        return false;
    }
}


// --------------------------------
// Merge a module map with this one
// --------------------------------
void ModuleMapTriplet::Merge(const ModuleMapTriplet& mm)
{
    // Loop on all entries of the module map in input
    for(const auto& mmentry : mm.Map()){

        std::vector<int long> modTriple = mmentry.first;
        
        //std::cout<<"Trying to add new triplet "<<modTriple[0]<<" "<<modTriple[1]<<" "<<modTriple[2]<<std::endl;

        if( m_ModMap.find(modTriple) != m_ModMap.end() ){
            //std::cout<<"already exist"<<std::endl;
            // Module link already exists in initial module map : add occurences & update min/max & update particles info only if not already on the vector

            int long size_arrayOriginal = m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.event_id.size();
            int long size_array = mmentry.second.ModuleTriplet_particlesInfo.event_id.size();


            //std::cout<<"Occurence original "<<m_ModMap.at(modTriple).occurence<<" + add "<<mmentry.second.occurence<<std::endl;

            //std::cout<<"# particles original "<<size_arrayOriginal<<" + add "<<size_array<<std::endl;
            //loop over the MM to be add
            for (int addIt = 0; addIt < size_array; addIt++){
                float eta = mmentry.second.ModuleTriplet_particlesInfo.eta[addIt];
                float pT = mmentry.second.ModuleTriplet_particlesInfo.pT[addIt];
                float v_x = mmentry.second.ModuleTriplet_particlesInfo.v_x[addIt];
                float v_y = mmentry.second.ModuleTriplet_particlesInfo.v_y[addIt];
                float v_z = mmentry.second.ModuleTriplet_particlesInfo.v_z[addIt];
                int pdgID = mmentry.second.ModuleTriplet_particlesInfo.pdgID[addIt];
                /*
                bool newParticle = true;
                //loop over the vector of the original MM and check if there are similar entry with the MM to add
                for (int i = 0; i < size_arrayOriginal; i++){
                    if( m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.eta[i] == eta &&
                        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.pT[i] == pT &&
                        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_x[i] == v_x &&
                        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_y[i] == v_y &&
                        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_z[i] == v_z &&
                        m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.pdgID[i] == pdgID ){
                            newParticle = false;
                            break;
                    }
                    
                }
                
                if (!newParticle) {
                    //std::cout<<"PU OVERLAY : already in MM"<<std::endl;
                    continue; //this is a particle already in the array (PU overlay)
                }
                */

                //std::cout<<"COUCOU CHARLINE J'UPDATE LA MM"<<std::endl;

                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.event_id.push_back(mmentry.second.ModuleTriplet_particlesInfo.event_id[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.particle_id.push_back(mmentry.second.ModuleTriplet_particlesInfo.particle_id[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.subevent.push_back(mmentry.second.ModuleTriplet_particlesInfo.subevent[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.barcode.push_back(mmentry.second.ModuleTriplet_particlesInfo.barcode[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.N_SP.push_back(mmentry.second.ModuleTriplet_particlesInfo.N_SP[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.pdgID.push_back(pdgID);

                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.eta.push_back(eta);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.phi.push_back(mmentry.second.ModuleTriplet_particlesInfo.phi[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.pT.push_back(pT);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_x.push_back(v_x);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_y.push_back(v_y);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.v_z.push_back(v_z);

                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_z0.push_back(mmentry.second.ModuleTriplet_particlesInfo.cut_z0[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_dphi.push_back(mmentry.second.ModuleTriplet_particlesInfo.cut_dphi[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_phiSlope.push_back(mmentry.second.ModuleTriplet_particlesInfo.cut_phiSlope[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_deta.push_back(mmentry.second.ModuleTriplet_particlesInfo.cut_deta[addIt]);

                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_diff_dzdr.push_back(mmentry.second.ModuleTriplet_particlesInfo.cut_diff_dzdr[addIt]);
                m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.cut_diff_dxdy.push_back(mmentry.second.ModuleTriplet_particlesInfo.cut_diff_dxdy[addIt]);

                //std::cout<<"IN PROGRESS "<<m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.event_id.size()<<std::endl;


            }

            //std::cout<<"MERGED "<<m_ModMap.at(modTriple).ModuleTriplet_particlesInfo.event_id.size()<<"\n"<<std::endl;

            m_ModMap.at(modTriple).occurence += mmentry.second.occurence;

            if( m_ModMap.at(modTriple).dphimax_12 < mmentry.second.dphimax_12 ) m_ModMap.at(modTriple).dphimax_12 = mmentry.second.dphimax_12;
            if( m_ModMap.at(modTriple).dphimax_23 < mmentry.second.dphimax_23 ) m_ModMap.at(modTriple).dphimax_23 = mmentry.second.dphimax_23;

            if( m_ModMap.at(modTriple).dphimin_12 > mmentry.second.dphimin_12 ) m_ModMap.at(modTriple).dphimin_12 = mmentry.second.dphimin_12;
            if( m_ModMap.at(modTriple).dphimin_23 > mmentry.second.dphimin_23 ) m_ModMap.at(modTriple).dphimin_23 = mmentry.second.dphimin_23;
            
            if( m_ModMap.at(modTriple).phiSlopemax_12 < mmentry.second.phiSlopemax_12 ) m_ModMap.at(modTriple).phiSlopemax_12 = mmentry.second.phiSlopemax_12;
            if( m_ModMap.at(modTriple).phiSlopemax_23 < mmentry.second.phiSlopemax_23 ) m_ModMap.at(modTriple).phiSlopemax_23 = mmentry.second.phiSlopemax_23;

            if( m_ModMap.at(modTriple).phiSlopemin_12 > mmentry.second.phiSlopemin_12 ) m_ModMap.at(modTriple).phiSlopemin_12 = mmentry.second.phiSlopemin_12;
            if( m_ModMap.at(modTriple).phiSlopemin_23 > mmentry.second.phiSlopemin_23 ) m_ModMap.at(modTriple).phiSlopemin_23 = mmentry.second.phiSlopemin_23;

            if( m_ModMap.at(modTriple).z0max_12 < mmentry.second.z0max_12 ) m_ModMap.at(modTriple).z0max_12 = mmentry.second.z0max_12;
            if( m_ModMap.at(modTriple).z0max_23 < mmentry.second.z0max_23 ) m_ModMap.at(modTriple).z0max_23 = mmentry.second.z0max_23;

            if( m_ModMap.at(modTriple).z0min_12 > mmentry.second.z0min_12 ) m_ModMap.at(modTriple).z0min_12 = mmentry.second.z0min_12;
            if( m_ModMap.at(modTriple).z0min_23 > mmentry.second.z0min_23 ) m_ModMap.at(modTriple).z0min_23 = mmentry.second.z0min_23; 
            
            if( m_ModMap.at(modTriple).detamax_12 < mmentry.second.detamax_12 ) m_ModMap.at(modTriple).detamax_12 = mmentry.second.detamax_12;
            if( m_ModMap.at(modTriple).detamax_23 < mmentry.second.detamax_23 ) m_ModMap.at(modTriple).detamax_23 = mmentry.second.detamax_23;

            if( m_ModMap.at(modTriple).detamin_12 > mmentry.second.detamin_12 ) m_ModMap.at(modTriple).detamin_12 = mmentry.second.detamin_12;
            if( m_ModMap.at(modTriple).detamin_23 > mmentry.second.detamin_23 ) m_ModMap.at(modTriple).detamin_23 = mmentry.second.detamin_23;

            if( m_ModMap.at(modTriple).diff_dzdr_min > mmentry.second.diff_dzdr_min ) m_ModMap.at(modTriple).diff_dzdr_min = mmentry.second.diff_dzdr_min;
            if( m_ModMap.at(modTriple).diff_dzdr_max < mmentry.second.diff_dzdr_max ) m_ModMap.at(modTriple).diff_dzdr_max = mmentry.second.diff_dzdr_max;
    
            if( m_ModMap.at(modTriple).diff_dydx_min > mmentry.second.diff_dydx_min ) m_ModMap.at(modTriple).diff_dydx_min = mmentry.second.diff_dydx_min;
            if( m_ModMap.at(modTriple).diff_dydx_max < mmentry.second.diff_dydx_max ) m_ModMap.at(modTriple).diff_dydx_max = mmentry.second.diff_dydx_max;

        }
        else{
            //std::cout<<"that is a new triplet"<<std::endl;
            // Module link already does not exist in initial module map: simple insertion
            m_ModMap[ modTriple ].occurence = mmentry.second.occurence;
            m_ModMap[ modTriple ].z0max_12 = mmentry.second.z0max_12;
            m_ModMap[ modTriple ].z0max_23 = mmentry.second.z0max_23;
            m_ModMap[ modTriple ].z0min_12 = mmentry.second.z0min_12;
            m_ModMap[ modTriple ].z0min_23 = mmentry.second.z0min_23;

            m_ModMap[ modTriple ].dphimax_12 = mmentry.second.dphimax_12;
            m_ModMap[ modTriple ].dphimax_23 = mmentry.second.dphimax_23;
            m_ModMap[ modTriple ].dphimin_12 = mmentry.second.dphimin_12;
            m_ModMap[ modTriple ].dphimin_23 = mmentry.second.dphimin_23;

            m_ModMap[ modTriple ].phiSlopemax_12 = mmentry.second.phiSlopemax_12;
            m_ModMap[ modTriple ].phiSlopemax_23 = mmentry.second.phiSlopemax_23;
            m_ModMap[ modTriple ].phiSlopemin_12 = mmentry.second.phiSlopemin_12;
            m_ModMap[ modTriple ].phiSlopemin_23 = mmentry.second.phiSlopemin_23;

            m_ModMap[ modTriple ].detamax_12 = mmentry.second.detamax_12;
            m_ModMap[ modTriple ].detamax_23 = mmentry.second.detamax_23;
            m_ModMap[ modTriple ].detamin_12 = mmentry.second.detamin_12;
            m_ModMap[ modTriple ].detamin_23 = mmentry.second.detamin_23;

            m_ModMap[ modTriple ].diff_dzdr_min = mmentry.second.diff_dzdr_min;
            m_ModMap[ modTriple ].diff_dzdr_max = mmentry.second.diff_dzdr_max;

            m_ModMap[ modTriple ].diff_dydx_min = mmentry.second.diff_dydx_min;
            m_ModMap[ modTriple ].diff_dydx_max = mmentry.second.diff_dydx_max;

            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.event_id = mmentry.second.ModuleTriplet_particlesInfo.event_id;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.particle_id = mmentry.second.ModuleTriplet_particlesInfo.particle_id;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.subevent = mmentry.second.ModuleTriplet_particlesInfo.subevent;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.barcode = mmentry.second.ModuleTriplet_particlesInfo.barcode;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.N_SP = mmentry.second.ModuleTriplet_particlesInfo.N_SP;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.pdgID = mmentry.second.ModuleTriplet_particlesInfo.pdgID;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.eta = mmentry.second.ModuleTriplet_particlesInfo.eta;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.phi = mmentry.second.ModuleTriplet_particlesInfo.phi;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.pT = mmentry.second.ModuleTriplet_particlesInfo.pT;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.v_x = mmentry.second.ModuleTriplet_particlesInfo.v_x;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.v_y = mmentry.second.ModuleTriplet_particlesInfo.v_y;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.v_z = mmentry.second.ModuleTriplet_particlesInfo.v_z;

            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_z0 = mmentry.second.ModuleTriplet_particlesInfo.cut_z0;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_dphi = mmentry.second.ModuleTriplet_particlesInfo.cut_dphi;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_phiSlope = mmentry.second.ModuleTriplet_particlesInfo.cut_phiSlope;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_deta = mmentry.second.ModuleTriplet_particlesInfo.cut_deta;

            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_diff_dzdr = mmentry.second.ModuleTriplet_particlesInfo.cut_diff_dzdr;
            m_ModMap[ modTriple ].ModuleTriplet_particlesInfo.cut_diff_dxdy = mmentry.second.ModuleTriplet_particlesInfo.cut_diff_dxdy;
        }
    }
}


void ModuleMapTriplet::copy(const ModuleMapTriplet& mm0){
    m_ModMap = mm0.Map();
}

void ModuleMapTriplet::Sort(const ModuleMapTriplet& mm){

    //======================
    //FIRST SORTING STEP:
    //There are connections mod1 -> mod2 and mod2 -> mod1 in the module map

    //to write the connections having a xwdirections
    std::map<std::vector<int long>,unsigned int> vect_ModuleTriplet_toKeep;
    //std::fstream both_directions;
    //both_directions.open("/sps/l2it/crougier/testing_zone/GNN/debug_topoSort/double_direction.txt", std::ios::out);

    ModuleMapTriplet MMtripletSorted;

    std::cout<<"Size sorted MM :"<< MMtripletSorted.Mapy().size()<<std::endl;

    int n_bothConnection = 0;
    for (auto& ModuleTriplet : mm.Map()){
        
        int long module1 = ModuleTriplet.first[0];
        int long module2 = ModuleTriplet.first[1];
        int long module3 = ModuleTriplet.first[2];

        unsigned int occurence = ModuleTriplet.second.occurence;

        double z0max12 = ModuleTriplet.second.z0max_12;
        double z0min12 = ModuleTriplet.second.z0min_12;
        double z0max23 = ModuleTriplet.second.z0max_23;
        double z0min23 = ModuleTriplet.second.z0min_23;

        double dphimax12 = ModuleTriplet.second.dphimax_12;
        double dphimin12 = ModuleTriplet.second.dphimin_12;
        double dphimax23 = ModuleTriplet.second.dphimax_23;
        double dphimin23 = ModuleTriplet.second.dphimin_23;

        double phiSlopemax12 = ModuleTriplet.second.phiSlopemax_12;
        double phiSlopemin12 = ModuleTriplet.second.phiSlopemin_12;
        double phiSlopemax23 = ModuleTriplet.second.phiSlopemax_23;
        double phiSlopemin23 = ModuleTriplet.second.phiSlopemin_23;

        double detamax12 = ModuleTriplet.second.detamax_12;
        double detamin12 = ModuleTriplet.second.detamin_12;
        double detamax23 = ModuleTriplet.second.detamax_23;
        double detamin23 = ModuleTriplet.second.detamin_23;

        double diff_dzdr_max = ModuleTriplet.second.diff_dzdr_max;
        double diff_dzdr_min = ModuleTriplet.second.diff_dzdr_min;
        double diff_dydx_max = ModuleTriplet.second.diff_dydx_max;
        double diff_dydx_min = ModuleTriplet.second.diff_dydx_min;

        //Add this connection to the final MM
        std::vector<int long> modTriple = ModuleTriplet.first;
        MMtripletSorted.Mapy()[ modTriple ].occurence = occurence;
        MMtripletSorted.Mapy()[ modTriple ].z0max_12 = z0max12;
        MMtripletSorted.Mapy()[ modTriple ].z0min_12 = z0min12;
        MMtripletSorted.Mapy()[ modTriple ].dphimax_12 = dphimax12;
        MMtripletSorted.Mapy()[ modTriple ].dphimin_12 = dphimin12;
        MMtripletSorted.Mapy()[ modTriple ].phiSlopemax_12 = phiSlopemax12;
        MMtripletSorted.Mapy()[ modTriple ].phiSlopemin_12 = phiSlopemin12;
        MMtripletSorted.Mapy()[ modTriple ].detamax_12 = detamax12;
        MMtripletSorted.Mapy()[ modTriple ].detamin_12 = detamin12;
        MMtripletSorted.Mapy()[ modTriple ].z0max_23 = z0max23;
        MMtripletSorted.Mapy()[ modTriple ].z0min_23 = z0min23;
        MMtripletSorted.Mapy()[ modTriple ].dphimax_23 = dphimax23;
        MMtripletSorted.Mapy()[ modTriple ].dphimin_23 = dphimin23;
        MMtripletSorted.Mapy()[ modTriple ].phiSlopemax_23 = phiSlopemax23;
        MMtripletSorted.Mapy()[ modTriple ].phiSlopemin_23 = phiSlopemin23;
        MMtripletSorted.Mapy()[ modTriple ].detamax_23 = detamax23;
        MMtripletSorted.Mapy()[ modTriple ].detamin_23 = detamin23;
        MMtripletSorted.Mapy()[ modTriple ].diff_dzdr_max = diff_dzdr_max;
        MMtripletSorted.Mapy()[ modTriple ].diff_dzdr_min = diff_dzdr_min;
        MMtripletSorted.Mapy()[ modTriple ].diff_dydx_max = diff_dydx_max;
        MMtripletSorted.Mapy()[ modTriple ].diff_dydx_min = diff_dydx_min;



        //Check if the connection is unique. That can be achieved if the count == 1 or the all the cuts values have the condition
        // min == max respect
        bool unique = false;
        if (occurence == 1) unique = true;
        else if (z0max12 == z0min12 && z0max23 == z0min23 
                && dphimax12 == dphimin12 && dphimax23 == dphimin23 
                && detamax12 == detamin12 && detamax23 == detamin23 
                && phiSlopemax12 == phiSlopemin12 && phiSlopemax23 == phiSlopemin23
                &&  diff_dzdr_max == diff_dzdr_min && diff_dydx_max == diff_dydx_min) unique = true;
        
        bool add = true;
        
        for (auto & MM : vect_ModuleTriplet_toKeep){
            //m1 - m2 - m3 is the connection already in the MM
            int long m1 = MM.first[0];
            int long m2 = MM.first[1];
            int long m3 = MM.first[2];
            int long unique2 = MM.second;

            //First module in common
            if ( ( m1 == module2 && m2 == module1)  || ( m2 == module2 && m1 == module3) ){
                //std::cout<<"1 Already seen: "<<m1<<" "<<m2<<" "<<m3<<" with occurence "<<unique2<<std::endl;
                //std::cout<<"1 Current: "<<module1<<" "<<module2<<" "<<module3<<" with occurence "<<occurence<<std::endl;
                //std::cout<< ModuleTriplet.second.z0max_12 <<" "<<ModuleTriplet.second.z0min_12<<std::endl;
                //both_directions <<m1<<" "<<m2<<" "<<m3<<" "<<unique2<<" "<<module1<<" "<<module2<<" "<<module3<<" "<<unique<<std::endl;
                add=false;
                n_bothConnection++;
                if (unique2 && !unique){
                    MMtripletSorted.Mapy().erase({m1,m2,m3});
                    continue;
                } else if(unique && !unique2){
                    MMtripletSorted.Mapy().erase({module1,module2,module3});
                    continue;
                } else if (unique > unique2){
                    MMtripletSorted.Mapy().erase({m1,m2,m3});
                    continue;
                } else{
                    MMtripletSorted.Mapy().erase({module1,module2,module3});
                    continue;
                }
            }
            else if ((m3 == module1 && m2 == module2) || (m3==module2 && m2 == module3)){
                //std::cout<<"2 Already seen: "<<m1<<" "<<m2<<" "<<m3<<" with occurence "<<unique2<<std::endl;
                //std::cout<<"2 Current: "<<module1<<" "<<module2<<" "<<module3<<" with occurence "<<occurence<<std::endl;
                //std::cout<< ModuleTriplet.second.z0max_12 <<" "<<ModuleTriplet.second.z0min_12<<std::endl;
                //both_directions <<m1<<" "<<m2<<" "<<m3<<" "<<unique2<<" "<<module1<<" "<<module2<<" "<<module3<<" "<<unique<<std::endl;
                add=false;
                n_bothConnection++;
                if (unique2 && !unique){
                    MMtripletSorted.Mapy().erase({m1,m2,m3});
                    continue;
                } else if(unique && !unique2){
                    MMtripletSorted.Mapy().erase({module1,module2,module3});
                    continue;
                } else if (unique > unique2){
                    MMtripletSorted.Mapy().erase({m1,m2,m3});
                    continue;
                } else{
                    MMtripletSorted.Mapy().erase({module1,module2,module3});
                    continue;
                }
            }
            else if ((m3 == module1 && m1 == module2) || (m3 == module2 && m1 == module3) ){
                //std::cout<<"3 Already seen: "<<m1<<" "<<m2<<" "<<m3<<" with occurence "<<unique2<<std::endl;
                //std::cout<<"3 Current: "<<module1<<" "<<module2<<" "<<module3<<" with occurence "<<occurence<<std::endl;
                //std::cout<< ModuleTriplet.second.z0max_12 <<" "<<ModuleTriplet.second.z0min_12<<std::endl;
                //both_directions <<m1<<" "<<m2<<" "<<m3<<" "<<unique2<<" "<<module1<<" "<<module2<<" "<<module3<<" "<<unique<<std::endl;
                add=false;
                n_bothConnection++;
                if (unique2 && !unique){
                    MMtripletSorted.Mapy().erase({m1,m2,m3});
                    continue;
                } else if(unique && !unique2){
                    MMtripletSorted.Mapy().erase({module1,module2,module3});
                    continue;
                } else if (unique > unique2){
                    MMtripletSorted.Mapy().erase({m1,m2,m3});
                    continue;
                } else{
                    MMtripletSorted.Mapy().erase({module1,module2,module3});
                    continue;
                }
            }
        }
        
        std::cout<<"Size sorted MM :"<< MMtripletSorted.Mapy().size()<<std::endl;
        // if true the connection is not seen  - so far - with a double direction
        if (add) vect_ModuleTriplet_toKeep.insert(std::pair<std::vector<int long>,unsigned>({module1,module2,module3},{unique}));
        //break;
        
    }
    std::cout<<"Double connections = "<<n_bothConnection<<" removed from the module map"<<std::endl;
    std::cout<<"Size sorted MM :"<< MMtripletSorted.Mapy().size()<<std::endl;
    
    

    TFile *RootFile = TFile::Open("/sps/l2it/CommonData/moduleMap/triplet/sortedMMs/SortedMMtripletMerged_3hits_ptCut1GeV_woutSec_events_0kto90k_woutElectron_woutOverlapSP.root", "RECREATE");
    RootFile->cd();
    RootFile->WriteObject(&MMtripletSorted,"ModuleMap");
    RootFile->Close();
    //both_directions.close();

    //======================
    //SECOND SORTING STEP:
    //This step is really just a sorting: we want to make sure that in the graph, 
    //the first nodes are the one attached to a hit closest to the IP
    //So that when looping on a graph a track can be build easily as the first node are
    //most likely the one where a track beggins
    //To do so, we need to put the module triplet coming from the center of the detector before the other one

 }


void ModuleMapTriplet::to_pandasDataframe(std::string outputDir, std::string dfName){

    std::fstream dataframe;
    std::cout<<outputDir +"/"+ dfName<<std::endl;
    dataframe.open(outputDir +"/"+ dfName, std::ios::out);

    for (auto& ModuleTriplet : m_ModMap){
        dataframe<<ModuleTriplet.first[0]<<" "
                    <<ModuleTriplet.first[1]<<" "
                    <<ModuleTriplet.first[2]<<" "
                    <<ModuleTriplet.second.occurence<<" "
                    <<ModuleTriplet.second.z0max_12<<" "
                    <<ModuleTriplet.second.z0min_12<<" "
                    <<ModuleTriplet.second.dphimax_12<<" "
                    <<ModuleTriplet.second.dphimin_12<<" "
                    <<ModuleTriplet.second.phiSlopemax_12<<" "
                    <<ModuleTriplet.second.phiSlopemin_12<<" "
                    <<ModuleTriplet.second.detamax_12<<" "
                    <<ModuleTriplet.second.detamin_12<<" "
                    <<ModuleTriplet.second.z0max_23<<" "
                    <<ModuleTriplet.second.z0min_23<<" "
                    <<ModuleTriplet.second.dphimax_23<<" "
                    <<ModuleTriplet.second.dphimin_23<<" "
                    <<ModuleTriplet.second.phiSlopemax_23<<" "
                    <<ModuleTriplet.second.phiSlopemin_23<<" "
                    <<ModuleTriplet.second.detamax_23<<" "
                    <<ModuleTriplet.second.detamin_23<<" "
                    <<ModuleTriplet.second.diff_dzdr_max<<" "
                    <<ModuleTriplet.second.diff_dzdr_min<<" "
                    <<ModuleTriplet.second.diff_dydx_max<<" "
                    <<ModuleTriplet.second.diff_dydx_min
                    <<std::endl;
    }
    dataframe.close();

}


void ModuleMapTriplet::study(std::string outputDir, std::string nameGeoInfo){

    //////////////////
    //Make some histograms
    //////////////////

        std::string path_RootFile = outputDir + "/MMstudyPlot.root";
        TFile* rootFile = TFile::Open(path_RootFile.c_str(), "RECREATE");

        //control plot
        TH1D *th1d_eventID = new TH1D("th1d_eventID","th1d_eventID",90000,0,90000);


        //full detector
        TH1D *th1d_occurence_TC_occurence = new TH1D("th1d_occurence_TC_occurence","th1d_occurence_TC_occurence",1000,0,1000);
        
        // occurence 
        //only pixel
        TH1D *th1d_occurence_TC_occurence_PPP = new TH1D("th1d_occurence_TC_occurence_PPP","th1d_occurence_TC_occurence_PPP",1000,0,1000);
        TH1D *th1d_occurence_TC_occurence_SSS = new TH1D("th1d_occurence_TC_occurence_SSS","th1d_occurence_TC_occurence_SSS",1000,0,1000);
        TH1D *th1d_occurence_TC_occurence_PPS = new TH1D("th1d_occurence_TC_occurence_PPS","th1d_occurence_TC_occurence_PPS",1000,0,1000);
        TH1D *th1d_occurence_TC_occurence_PSS = new TH1D("th1d_occurence_TC_occurence_PSS","th1d_occurence_TC_occurence_PSS",1000,0,1000);
        TH1D *th1d_occurence_TC_occurence_others = new TH1D("th1d_occurence_TC_occurence_others","th1d_occurence_TC_occurence_others",1000,0,1000);
        
    
    //////////////////

    std::multimap<long,struct info> map_ID_info = get_geometry_information(nameGeoInfo);
    std::cout<<"There are "<<map_ID_info.size()<<" modules."<<std::endl;

    std::cout<<m_ModMap.size()<<" connections in the MM."<<std::endl;

    //std::vector<int> n_connections_conferenceCuts;
    int n_connections_conferenceCuts = 0;
    int n_connections_conferenceCuts_1 = 0;
    int n_connections_conferenceCuts_0 = 0;
    int n_connections_conferenceCuts_00 = 0;
    int n_connections_conferenceCuts_2 = 0;
    int n_connections_conferenceCuts_3 = 0;
    int n_connections_conferenceCuts_4 = 0;
    int n_connections_conferenceCuts_5 = 0;
    int n_connections_conferenceCuts_6 = 0;
    int n_connections_conferenceCuts_7 = 0;
    int n_connections_conferenceCuts_8 = 0;
    int n_connections_conferenceCuts_9 = 0;
    int n_connections_conferenceCuts_10 = 0;
    int n_connections_conferenceCuts_11 = 0;
    int n_connections_conferenceCuts_12 = 0;
    int n_connections_conferenceCuts_13 = 0;
    int n_connections_conferenceCuts_14 = 0;
    int n_connections_conferenceCuts_15 = 0;
    int n_connections_conferenceCuts_16 = 0;
    int n_connections_conferenceCuts_17 = 0;
    int n_connections_conferenceCuts_18 = 0;
    int n_connections_conferenceCuts_19 = 0;
    int n_connections_conferenceCuts_80 = 0;
    int n_connections_conferenceCuts_81 = 0;
    int n_connections_conferenceCuts_82 = 0;
    int n_connections_conferenceCuts_tot = 0;

    int tot_connections = 0;
    int pass_tot_connections = 0;

    int n_PPP = 0;
    int n_PPS = 0;
    int n_PSS = 0;
    int n_SSS = 0;
    int n_PSP = 0;
    int n_SPS = 0;
    int n_SSP = 0;
    int n_SPP = 0;
    int others = 0;

    int n_PPP_cuts = 0;
    int n_PPS_cuts = 0;
    int n_PSS_cuts = 0;
    int n_SSS_cuts = 0;
    int n_PSP_cuts = 0;
    int n_SPS_cuts = 0;
    int n_SSP_cuts = 0;
    int n_SPP_cuts = 0;
    int others_cuts = 0;

    for (auto& ModuleTriplet : m_ModMap){

        auto module1 = ModuleTriplet.first[0];
        auto module2 = ModuleTriplet.first[1];
        auto module3 = ModuleTriplet.first[2];

        auto it1 = map_ID_info.find(module1);
        float r_module1 = R(it1->second.x_centerMod, it1->second.y_centerMod);
        float eta_module1 = Eta(it1->second.x_centerMod, it1->second.y_centerMod, it1->second.z_centerMod);

        auto it2 = map_ID_info.find(module2);
        float r_module2 = R(it2->second.x_centerMod, it2->second.y_centerMod);
        float eta_module2 = Eta(it2->second.x_centerMod, it2->second.y_centerMod, it2->second.z_centerMod);

        auto it3 = map_ID_info.find(module3);
        float r_module3 = R(it3->second.x_centerMod, it3->second.y_centerMod);
        float eta_module3 = Eta(it3->second.x_centerMod, it3->second.y_centerMod, it3->second.z_centerMod);

    
        // sub-detectors plots and transitions region plots
        bool PPP = false;
        bool SSS = false;
        bool PPS = false;
        bool PSS = false;
        bool othersTransition = false;

        if (it1->second.hardware == "PIXEL" && it2->second.hardware == "PIXEL" && it3->second.hardware == "PIXEL"){
            PPP = true;
            n_PPP++;
        }
        else if (it1->second.hardware == "STRIP" && it2->second.hardware == "STRIP" && it3->second.hardware == "STRIP"){
            SSS=true;
            n_SSS++;
        }
        else if (it1->second.hardware == "PIXEL" && it2->second.hardware == "PIXEL" && it3->second.hardware == "STRIP"){
            PPS = true;
            n_PPS++;
        }
        else if (it1->second.hardware == "PIXEL" && it2->second.hardware == "STRIP" && it3->second.hardware == "STRIP"){
            PSS = true;
            n_PSS++;
        }
        else if (it1->second.hardware == "PIXEL" && it2->second.hardware == "STRIP" && it3->second.hardware == "PIXEL"){
            n_PSP++;
        }
        else if (it1->second.hardware == "STRIP" && it2->second.hardware == "PIXEL" && it3->second.hardware == "STRIP"){
            n_SPS++;
        }
        else if (it1->second.hardware == "STRIP" && it2->second.hardware == "STRIP" && it3->second.hardware == "PIXEL"){
            n_SSP++;
        }
        else if (it1->second.hardware == "STRIP" && it2->second.hardware == "PIXEL" && it3->second.hardware == "PIXEL"){
            n_SPP++;
        }
        else{
            othersTransition = true;
            others++;
        }
            

            
    
        //////////////////

        int N_particles = ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id.size();
        int count_with_cuts = 0;
        int count_with_cuts_0 = 0;
        int count_with_cuts_00 = 0;
        int count_with_cuts_1 = 0;
        int count_with_cuts_2 = 0;
        int count_with_cuts_3 = 0;
        int count_with_cuts_4 = 0;
        int count_with_cuts_5 = 0;
        int count_with_cuts_6 = 0;
        int count_with_cuts_7 = 0;
        int count_with_cuts_8 = 0;
        int count_with_cuts_9 = 0;
        int count_with_cuts_10 = 0;
        int count_with_cuts_11 = 0;
        int count_with_cuts_12 = 0;
        int count_with_cuts_13 = 0;
        int count_with_cuts_14 = 0;
        int count_with_cuts_15 = 0;
        int count_with_cuts_16 = 0;
        int count_with_cuts_17 = 0;
        int count_with_cuts_18 = 0;
        int count_with_cuts_19 = 0;
        int count_with_cuts_80 = 0;
        int count_with_cuts_81 = 0;
        int count_with_cuts_82 = 0;
        int count_with_cuts_tot = 0;
        for (int i=0; i<N_particles; i++){

            int event_id = ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id[i];

            if (ModuleTriplet.second.ModuleTriplet_particlesInfo.particle_id[i]==0) std::cout<<"PID 0: BUG"<<std::endl;

            float pT = ModuleTriplet.second.ModuleTriplet_particlesInfo.pT[i];
            int barcode = ModuleTriplet.second.ModuleTriplet_particlesInfo.barcode[i];
            float eta = ModuleTriplet.second.ModuleTriplet_particlesInfo.eta[i];
            float vx = ModuleTriplet.second.ModuleTriplet_particlesInfo.v_x[i];
            float vy = ModuleTriplet.second.ModuleTriplet_particlesInfo.v_y[i];
            float vr = std::sqrt(vx*vx + vy*vy);
            int pdgID = ModuleTriplet.second.ModuleTriplet_particlesInfo.pdgID[i];
            if ( !pass_conference_cuts(pT, barcode, eta, vr, pdgID) ) continue;
            

            th1d_eventID->Fill(event_id);

            
            if (event_id <= 1000 ) {
                count_with_cuts_00++;
            }
            else if (event_id > 1000 && event_id <= 2000) {
                count_with_cuts_0++;
            }
            else if (event_id > 2000 && event_id <= 3000) {
                count_with_cuts++;
            }
            else if (event_id > 3000 && event_id <= 4000) {
                count_with_cuts_1++;
            }
            else if (event_id > 4000 && event_id <= 5000) {
                count_with_cuts_2++;
            }
            else if (event_id > 5000 && event_id <= 6000) {
                count_with_cuts_3++;
            }
            else if (event_id > 6000 && event_id <= 7000) {
                count_with_cuts_4++;
            }
            else if (event_id > 7000 && event_id <= 8000) {
                count_with_cuts_5++;
            }
            else if (event_id > 8000 && event_id <= 9000) {
                count_with_cuts_6++;
            }
            else if (event_id > 9000 && event_id <= 10000) {
                count_with_cuts_7++;
            }
            else if (event_id > 10000 && event_id <= 11000) {
                count_with_cuts_8++;
            }
            else if (event_id > 11000 && event_id <= 12000) {
                count_with_cuts_9++;
            }
            else if (event_id > 12000 && event_id <= 13000) {
                count_with_cuts_10++;
            }
            else if (event_id > 13000 && event_id <= 14000) {
                count_with_cuts_11++;
            }
            else if (event_id > 14000 && event_id <= 15000) {
                count_with_cuts_12++;
            }
            else if (event_id > 15000 && event_id <= 16000) {
                count_with_cuts_13++;
            }
            else if (event_id > 16000 && event_id <= 17000) {
                count_with_cuts_14++;
            }
            else if (event_id > 17000 && event_id <= 18000) {
                count_with_cuts_15++;
            }
            else if (event_id > 18000 && event_id <= 19000) {
                count_with_cuts_16++;
            }
            else if (event_id > 19000 && event_id <= 20000) {
                count_with_cuts_17++;
            }
            else if (event_id > 20000 && event_id <= 21000) {
                count_with_cuts_18++;
            }
            else if (event_id > 21000 && event_id <= 22000) {
                count_with_cuts_19++;
            }
            else if (event_id > 80000 && event_id <= 81000) {
                count_with_cuts_80++;
            }
            else if (event_id > 81000 && event_id <= 82000) {
                count_with_cuts_81++;
            }
            else if (event_id > 82000 && event_id <= 83000) {
                count_with_cuts_82++;
            }
            count_with_cuts_tot++;



            /*
            //////////////////
            //Fill histograms conference cuts
            //////////////////
            
                if (PPP) {
                    th1d_frequency_TC_pixel_ConfCuts->Fill(count_with_cuts);
                }
                else if(SSS) {
                    th1d_frequency_TC_strip_ConfCuts->Fill(count_with_cuts);
                }
                else {
                    th1d_frequency_TC_transitions_ConfCuts->Fill(count_with_cuts);
                }
            */
            //////////////////
            if (it1->second.hardware == "STRIP" && it2->second.hardware == "PIXEL" && it3->second.hardware == "PIXEL"){
            std::cout<<"SPP connections by particle "
                    <<ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id[i]<<" "
                    <<ModuleTriplet.second.ModuleTriplet_particlesInfo.particle_id[i]<<std::endl;
            }
            
        }

        // full detector plots
            th1d_occurence_TC_occurence->Fill(ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id.size());
            if (PPP) {
                th1d_occurence_TC_occurence_PPP->Fill(ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id.size());
            }
            else if(SSS) {
                th1d_occurence_TC_occurence_SSS->Fill(ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id.size());
            }
            else if(PPS){
                th1d_occurence_TC_occurence_PPS->Fill(ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id.size());
            }
            else if(PSS){
                th1d_occurence_TC_occurence_PSS->Fill(ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id.size());
            }
            else if(othersTransition){
                th1d_occurence_TC_occurence_others->Fill(ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id.size());
            }


        if (count_with_cuts > 0) n_connections_conferenceCuts++;
         if (count_with_cuts_00 > 0) n_connections_conferenceCuts_00++;
        if (count_with_cuts_1 > 0) n_connections_conferenceCuts_1++;
        if (count_with_cuts_0 > 0) n_connections_conferenceCuts_0++;
        if (count_with_cuts_2 > 0) n_connections_conferenceCuts_2++;
        if (count_with_cuts_3 > 0) n_connections_conferenceCuts_3++;
        if (count_with_cuts_4 > 0) n_connections_conferenceCuts_4++;
        if (count_with_cuts_5 > 0) n_connections_conferenceCuts_5++;
        if (count_with_cuts_6 > 0) n_connections_conferenceCuts_6++;
        if (count_with_cuts_7 > 0) n_connections_conferenceCuts_7++;
        if (count_with_cuts_8 > 0) n_connections_conferenceCuts_8++;
        if (count_with_cuts_9 > 0) n_connections_conferenceCuts_9++;
        if (count_with_cuts_10 > 0) n_connections_conferenceCuts_10++;
        if (count_with_cuts_11 > 0) n_connections_conferenceCuts_11++;
        if (count_with_cuts_12 > 0) n_connections_conferenceCuts_12++;
        if (count_with_cuts_13 > 0) n_connections_conferenceCuts_13++;
        if (count_with_cuts_14 > 0) n_connections_conferenceCuts_14++;
        if (count_with_cuts_15 > 0) n_connections_conferenceCuts_15++;
        if (count_with_cuts_16 > 0) n_connections_conferenceCuts_16++;
        if (count_with_cuts_17 > 0) n_connections_conferenceCuts_17++;
        if (count_with_cuts_18 > 0) n_connections_conferenceCuts_18++;
        if (count_with_cuts_19 > 0) n_connections_conferenceCuts_19++;
        if (count_with_cuts_80 > 0) n_connections_conferenceCuts_80++;
        if (count_with_cuts_81 > 0) n_connections_conferenceCuts_81++;
        if (count_with_cuts_82 > 0) n_connections_conferenceCuts_82++;
        if (count_with_cuts_tot > 0) n_connections_conferenceCuts_tot++;

        if (count_with_cuts_tot==0) continue;

        if (PPP){
            n_PPP_cuts++;
        }
        else if (SSS){
            n_SSS_cuts++;
        }
        else if (PPS){
            n_PPS_cuts++;
        }
        else if (PSS){
            n_PSS_cuts++;
        }
        else if (it1->second.hardware == "PIXEL" && it2->second.hardware == "STRIP" && it3->second.hardware == "PIXEL"){
            n_PSP_cuts++;
        }
        else if (it1->second.hardware == "STRIP" && it2->second.hardware == "PIXEL" && it3->second.hardware == "STRIP"){
            n_SPS_cuts++;
        }
        else if (it1->second.hardware == "STRIP" && it2->second.hardware == "STRIP" && it3->second.hardware == "PIXEL"){
            n_SSP_cuts++;
        }
        else if (it1->second.hardware == "STRIP" && it2->second.hardware == "PIXEL" && it3->second.hardware == "PIXEL"){
            n_SPP_cuts++;
        }
        else{
            others_cuts++;
        }
        
        //break;
    }

    std::cout<<n_connections_conferenceCuts_00<<" 0k to 1k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_0<<" 1k to 2k"<<std::endl;
    std::cout<<n_connections_conferenceCuts<<" 2k to 3k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_1<<" 3k to 4k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_2<<" 4k to 5k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_3<<" 5k to 6k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_4<<" 6k to 7k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_5<<" 7k to 8k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_6<<" 8k to 9k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_7<<" 9k to 10k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_8<<" 10k to 11k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_9<<" 11k to 12k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_10<<" 12k to 13k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_11<<" 13k to 14k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_12<<" 14k to 15k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_13<<" 15k to 16k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_14<<" 16k to 17k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_15<<" 17k to 18k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_16<<" 18k to 19k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_17<<" 19k to 20k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_18<<" 20k to 21k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_19<<" 21k to 22k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_80<<" 80k to 81k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_81<<" 81k to 82k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_82<<" 82k to 83k"<<std::endl;
    std::cout<<n_connections_conferenceCuts_tot<<" tot"<<std::endl;

    std::cout<<"######### tripletConnections kind"<<"\n"
             <<"There are "<<m_ModMap.size()<<" connections in the MM."
             <<"\n     - "<<n_PPP<<" PPP connections."
             <<"\n     - "<<n_PPS<<" PPS connections."
             <<"\n     - "<<n_PSS<<" PSS connections."
             <<"\n     - "<<n_SSS<<" SSS connections."
             <<"\n     - "<<n_PSP<<" PSP connections."
             <<"\n     - "<<n_SPS<<" SPS connections."
             <<"\n     - "<<n_SSP<<" SSP connections."
             <<"\n     - "<<n_SPP<<" SPP connections."
             <<"\n     - "<<others<<" others connections."
             <<std::endl;


    std::cout<<"There are "<<n_connections_conferenceCuts_tot<<" connections in the MM passing the cuts."
             <<"\n     - "<<n_PPP_cuts<<" PPP connections."
             <<"\n     - "<<n_PPS_cuts<<" PPS connections."
             <<"\n     - "<<n_PSS_cuts<<" PSS connections."
             <<"\n     - "<<n_SSS_cuts<<" SSS connections."
             <<"\n     - "<<n_PSP_cuts<<" PSP connections."
             <<"\n     - "<<n_SPS_cuts<<" SPS connections."
             <<"\n     - "<<n_SSP_cuts<<" SSP connections."
             <<"\n     - "<<n_SPP_cuts<<" SPP connections."
             <<"\n     - "<<others_cuts<<" others connections."
             <<std::endl;

    std::cout<<m_ModMap.size() - (n_PPP + n_PPS + n_PSS + n_SSS + n_PSP + n_SPS + n_SSP + n_SPP) <<std::endl;
    std::cout<<n_connections_conferenceCuts_tot - (n_PPP_cuts + n_PPS_cuts + n_PSS_cuts + n_SSS_cuts + n_PSP_cuts + n_SPS_cuts + n_SSP_cuts + n_SPP_cuts) <<std::endl;
    //////////////////
    //Write histograms
    //////////////////
    
        rootFile->cd();

        th1d_eventID->Write();

        th1d_occurence_TC_occurence->Write();
        

        th1d_occurence_TC_occurence_PPP->Write();
        th1d_occurence_TC_occurence_PPS->Write();
        th1d_occurence_TC_occurence_PSS->Write();
        th1d_occurence_TC_occurence_SSS->Write();
        th1d_occurence_TC_occurence_others->Write();


        rootFile->Close();

    //////////////////

}


bool ModuleMapTriplet::writeTTree(std::string outputDir, std::string MMname){

    std::cout<<"Write the MM "<< MMname<<" in "<<outputDir<<std::endl;

    std::string path_RootFile = "";
    if (MMname == ""){
        path_RootFile = outputDir;
    }else{
        path_RootFile = joinPaths(outputDir, MMname);
    }
    
    TFile* RootFile = TFile::Open(path_RootFile.c_str(), "RECREATE");
    TTree* treeModuleTriplets = new TTree("TreeModuleTriplet","Tree containing the module triplet' features");

    int long module1 = 0;
    int long module2= 0;
    int long module3= 0;

    unsigned int occurence = 0;

    double z0max_12= 0.;
    double z0min_12= 0.;
    double dphimax_12= 0.;
    double dphimin_12= 0.;
    double phiSlopemax_12= 0.;
    double phiSlopemin_12= 0.;
    double detamax_12= 0.;
    double detamin_12= 0.;
    double z0max_23= 0.;
    double z0min_23= 0.;
    double dphimax_23= 0.;
    double dphimin_23= 0.;
    double phiSlopemax_23= 0.;
    double phiSlopemin_23= 0.;
    double detamax_23= 0.;
    double detamin_23= 0.;
    double diff_dzdr_max= 0.;
    double diff_dzdr_min= 0.;
    double diff_dydx_max= 0.;
    double diff_dydx_min= 0.;

    std::vector<int> event_id = {};
    std::vector<int long> particle_id = {};
    std::vector<int> subevent = {};
    std::vector<int> barcode = {};
    std::vector<int> N_SP = {};
    std::vector<int> pdgID = {};
    std::vector<float> eta = {};
    std::vector<float> phi = {};
    std::vector<float> pT = {};
    std::vector<float> v_x = {};
    std::vector<float> v_y = {};
    std::vector<float> v_z = {};
    std::vector<std::pair<double,double>> cut_z0 = {}; //two entries per index: 12 and 23
    std::vector<std::pair<double,double>> cut_dphi = {};
    std::vector<std::pair<double,double>> cut_phiSlope = {};
    std::vector<std::pair<double,double>> cut_deta = {};

    std::vector<double> cut_diff_dzdr = {};
    std::vector<double> cut_diff_dxdy = {};

    //gROOT->ProcessLine("#include <vector>");
    //Set up the branch
    treeModuleTriplets->Branch("Module1",&module1,"Module1/l");
    treeModuleTriplets->Branch("Module2",&module2,"Module2/l");
    treeModuleTriplets->Branch("Module3",&module3,"Module3/l");
    treeModuleTriplets->Branch("Occurence",&occurence,"Occurence/i");

    treeModuleTriplets->Branch("z0max_12",&z0max_12,"z0max_12/D");
    treeModuleTriplets->Branch("z0min_12",&z0min_12,"z0min_12/D");
    treeModuleTriplets->Branch("dphimax_12",&dphimax_12,"dphimax_12/D");
    treeModuleTriplets->Branch("dphimin_12",&dphimin_12,"dphimin_12/D");
    treeModuleTriplets->Branch("phiSlopemax_12",&phiSlopemax_12,"phiSlopemax_12/D");
    treeModuleTriplets->Branch("phiSlopemin_12",&phiSlopemin_12,"phiSlopemin_12/D");
    treeModuleTriplets->Branch("detamax_12",&detamax_12,"detamax_12/D");
    treeModuleTriplets->Branch("detamin_12",&detamin_12,"detamin_12/D");
    treeModuleTriplets->Branch("z0max_23",&z0max_23,"z0max_23/D");
    treeModuleTriplets->Branch("z0min_23",&z0min_23,"z0min_23/D");
    treeModuleTriplets->Branch("dphimax_23",&dphimax_23,"dphimax_23/D");
    treeModuleTriplets->Branch("dphimin_23",&dphimin_23,"dphimin_23/D");
    treeModuleTriplets->Branch("phiSlopemax_23",&phiSlopemax_23,"phiSlopemax_23/D");
    treeModuleTriplets->Branch("phiSlopemin_23",&phiSlopemin_23,"phiSlopemin_23/D");
    treeModuleTriplets->Branch("detamax_23",&detamax_23,"detamax_23/D");
    treeModuleTriplets->Branch("detamin_23",&detamin_23,"detamin_23/D");
    treeModuleTriplets->Branch("diff_dzdr_max",&diff_dzdr_max,"diff_dzdr_max/D");
    treeModuleTriplets->Branch("diff_dzdr_min",&diff_dzdr_min,"diff_dzdr_min/D");
    treeModuleTriplets->Branch("diff_dydx_max",&diff_dydx_max, "diff_dydx_max/D");
    treeModuleTriplets->Branch("diff_dydx_min",&diff_dydx_min, "diff_dydx_min/D");
    
    treeModuleTriplets->Branch("event_id","std::vector<int>",&event_id);
    treeModuleTriplets->Branch("particle_id","std::vector<int long>",&particle_id);
    treeModuleTriplets->Branch("subevent","std::vector<int>", &subevent); //PU or HS
    treeModuleTriplets->Branch("barcode","std::vector<int>", &barcode); 
    treeModuleTriplets->Branch("N_SP","std::vector<int>", &N_SP); //on different modules, e.g split SPs = 1
    treeModuleTriplets->Branch("pdgID","std::vector<int>", &pdgID);
    treeModuleTriplets->Branch("eta","std::vector<float>",&eta);
    treeModuleTriplets->Branch("phi","std::vector<float>",&phi);
    treeModuleTriplets->Branch("pT","std::vector<float>",&pT);
    treeModuleTriplets->Branch("v_x","std::vector<float>",&v_x);
    treeModuleTriplets->Branch("v_y","std::vector<float>",&v_y);
    treeModuleTriplets->Branch("v_z","std::vector<float>",&v_z);
    treeModuleTriplets->Branch("cut_z0","std::vector<std::pair<double,double>>",&cut_z0); //two entries per index: 12 and 23
    treeModuleTriplets->Branch("cut_dphi","std::vector<std::pair<double,double>>",&cut_dphi);
    treeModuleTriplets->Branch("cut_phiSlope","std::vector<std::pair<double,double>>",&cut_phiSlope);
    treeModuleTriplets->Branch("cut_deta","std::vector<std::pair<double,double>>",&cut_deta);
    treeModuleTriplets->Branch("cut_diff_dzdr","std::vector<double>",&cut_diff_dzdr);
    treeModuleTriplets->Branch("cut_diff_dxdy","std::vector<double>",&cut_diff_dxdy);


    //Save module per module connection in the MM (because of the 1GB limit per buffer in ROOT)
    int c = 0;
    for(auto &mmentry : m_ModMap){

        module1 = mmentry.first[0];
        module2 = mmentry.first[1];
        module3 = mmentry.first[2];

        occurence = mmentry.second.occurence;

        z0max_12= mmentry.second.z0max_12;
        z0min_12= mmentry.second.z0min_12;
        dphimax_12= mmentry.second.dphimax_12;
        dphimin_12= mmentry.second.dphimin_12;
        phiSlopemax_12= mmentry.second.phiSlopemax_12;
        phiSlopemin_12= mmentry.second.phiSlopemin_12;
        detamax_12= mmentry.second.detamax_12;
        detamin_12= mmentry.second.detamin_12;
        z0max_23= mmentry.second.z0max_23;
        z0min_23= mmentry.second.z0min_23;
        dphimax_23= mmentry.second.dphimax_23;
        dphimin_23= mmentry.second.dphimin_23;
        phiSlopemax_23  = mmentry.second.phiSlopemax_23;
        phiSlopemin_23= mmentry.second.phiSlopemin_23;
        detamax_23= mmentry.second.detamax_23;
        detamin_23= mmentry.second.detamin_23;
        diff_dzdr_max= mmentry.second.diff_dzdr_max;
        diff_dzdr_min= mmentry.second.diff_dzdr_min;
        diff_dydx_max= mmentry.second.diff_dydx_max;
        diff_dydx_min= mmentry.second.diff_dydx_min;

        event_id = mmentry.second.ModuleTriplet_particlesInfo.event_id;
        particle_id = mmentry.second.ModuleTriplet_particlesInfo.particle_id;
        subevent= mmentry.second.ModuleTriplet_particlesInfo.subevent; 
        barcode= mmentry.second.ModuleTriplet_particlesInfo.barcode; 
        N_SP= mmentry.second.ModuleTriplet_particlesInfo.N_SP;
        pdgID= mmentry.second.ModuleTriplet_particlesInfo.pdgID;
        eta= mmentry.second.ModuleTriplet_particlesInfo.eta;
        phi= mmentry.second.ModuleTriplet_particlesInfo.phi;
        pT= mmentry.second.ModuleTriplet_particlesInfo.pT;
        v_x= mmentry.second.ModuleTriplet_particlesInfo.v_x;
        v_y= mmentry.second.ModuleTriplet_particlesInfo.v_y;
        v_z= mmentry.second.ModuleTriplet_particlesInfo.v_z;
        cut_z0= mmentry.second.ModuleTriplet_particlesInfo.cut_z0;
        cut_dphi= mmentry.second.ModuleTriplet_particlesInfo.cut_dphi;
        cut_phiSlope= mmentry.second.ModuleTriplet_particlesInfo.cut_phiSlope;
        cut_deta= mmentry.second.ModuleTriplet_particlesInfo.cut_deta;
        cut_diff_dzdr= mmentry.second.ModuleTriplet_particlesInfo.cut_diff_dzdr;
        cut_diff_dxdy= mmentry.second.ModuleTriplet_particlesInfo.cut_diff_dxdy;

        /*
        for(int i=0; i<event_id.size(); i++){
            std::cout<<event_id[i]<<" "<<particle_id[i]<<std::endl;
        }
        */
        //std::cout<<"occurence "<<occurence<<std::endl;
        //std::cout<<"Vector event_id size "<<event_id.size()<<std::endl;
        //std::cout<<module1<<" "<<module2<<" "<<module3<<std::endl;

        treeModuleTriplets->Fill();
    }

    RootFile->cd();
    treeModuleTriplets->Write();
    RootFile->Close();

    return true;

}





bool ModuleMapTriplet::readTTree(std::string inputMM){

    std::cout<<"\nRead the MM in "<<inputMM<<std::endl;
    TFile* RootFile = TFile::Open(inputMM.c_str(), "READ");
    if( !RootFile ) throw std::invalid_argument("Cannot open file "+inputMM);

    TTree* treeModuleTriplets = (TTree*)RootFile->Get("TreeModuleTriplet");


    ULong64_t module1;
    ULong64_t module2;
    ULong64_t module3;

    UInt_t occurence ;

    double z0max_12;
    double z0min_12;
    double dphimax_12;
    double dphimin_12;
    double phiSlopemax_12;
    double phiSlopemin_12;
    double detamax_12;
    double detamin_12;
    double z0max_23;
    double z0min_23;
    double dphimax_23;
    double dphimin_23;
    double phiSlopemax_23;
    double phiSlopemin_23;
    double detamax_23;
    double detamin_23;
    double diff_dzdr_max;
    double diff_dzdr_min;
    double diff_dydx_max;
    double diff_dydx_min;

    std::vector<int>* event_id = new std::vector<int>();
    std::vector<int long> *particle_id = new std::vector<int long>();
    std::vector<int> *subevent = new std::vector<int>();
    std::vector<int> *barcode = new std::vector<int>();
    std::vector<int> *N_SP = new std::vector<int>();
    std::vector<int> *pdgID = new std::vector<int>();
    std::vector<float> *eta = new std::vector<float>();
    std::vector<float> *phi = new std::vector<float>();
    std::vector<float> *pT = new std::vector<float>();
    std::vector<float> *v_x = new std::vector<float>();
    std::vector<float> *v_y = new std::vector<float>();
    std::vector<float> *v_z = new std::vector<float>();
    std::vector<std::pair<double,double>> *cut_z0 = new std::vector<std::pair<double,double>>(); //two entries per index: 12 and 23
    std::vector<std::pair<double,double>> *cut_dphi = new std::vector<std::pair<double,double>>();
    std::vector<std::pair<double,double>> *cut_phiSlope = new std::vector<std::pair<double,double>>();
    std::vector<std::pair<double,double>> *cut_deta = new std::vector<std::pair<double,double>>();

    std::vector<double> *cut_diff_dzdr = new std::vector<double>();
    std::vector<double> *cut_diff_dxdy = new std::vector<double>();
    
    //Set up the branch
    treeModuleTriplets->SetBranchAddress("Module1",&module1);
    treeModuleTriplets->SetBranchAddress("Module2",&module2);
    treeModuleTriplets->SetBranchAddress("Module3",&module3);
    
    treeModuleTriplets->SetBranchAddress("Occurence",&occurence);
    
    treeModuleTriplets->SetBranchAddress("z0max_12",&z0max_12);
    treeModuleTriplets->SetBranchAddress("z0min_12",&z0min_12);
    treeModuleTriplets->SetBranchAddress("dphimax_12",&dphimax_12);
    treeModuleTriplets->SetBranchAddress("dphimin_12",&dphimin_12);
    treeModuleTriplets->SetBranchAddress("phiSlopemax_12",&phiSlopemax_12);
    treeModuleTriplets->SetBranchAddress("phiSlopemin_12",&phiSlopemin_12);
    treeModuleTriplets->SetBranchAddress("detamax_12",&detamax_12);
    treeModuleTriplets->SetBranchAddress("detamin_12",&detamin_12);
    treeModuleTriplets->SetBranchAddress("z0max_23",&z0max_23);
    treeModuleTriplets->SetBranchAddress("z0min_23",&z0min_23);
    treeModuleTriplets->SetBranchAddress("dphimax_23",&dphimax_23);
    treeModuleTriplets->SetBranchAddress("dphimin_23",&dphimin_23);
    treeModuleTriplets->SetBranchAddress("phiSlopemax_23",&phiSlopemax_23);
    treeModuleTriplets->SetBranchAddress("phiSlopemin_23",&phiSlopemin_23);
    treeModuleTriplets->SetBranchAddress("detamax_23",&detamax_23);
    treeModuleTriplets->SetBranchAddress("detamin_23",&detamin_23);
    treeModuleTriplets->SetBranchAddress("diff_dzdr_max",&diff_dzdr_max);
    treeModuleTriplets->SetBranchAddress("diff_dzdr_min",&diff_dzdr_min);
    treeModuleTriplets->SetBranchAddress("diff_dydx_max",&diff_dydx_max);
    treeModuleTriplets->SetBranchAddress("diff_dydx_min",&diff_dydx_min);

    treeModuleTriplets->SetBranchAddress("event_id",&event_id);
    treeModuleTriplets->SetBranchAddress("particle_id",&particle_id);
    treeModuleTriplets->SetBranchAddress("subevent",&subevent);
    treeModuleTriplets->SetBranchAddress("barcode",&barcode);
    treeModuleTriplets->SetBranchAddress("N_SP",&N_SP);
    treeModuleTriplets->SetBranchAddress("pdgID",&pdgID);
    treeModuleTriplets->SetBranchAddress("eta",&eta);
    treeModuleTriplets->SetBranchAddress("phi",&phi);
    treeModuleTriplets->SetBranchAddress("pT",&pT);
    treeModuleTriplets->SetBranchAddress("v_x",&v_x);
    treeModuleTriplets->SetBranchAddress("v_y",&v_y);
    treeModuleTriplets->SetBranchAddress("v_z",&v_z);
    treeModuleTriplets->SetBranchAddress("cut_z0",&cut_z0);
    treeModuleTriplets->SetBranchAddress("cut_dphi",&cut_dphi);
    treeModuleTriplets->SetBranchAddress("cut_phiSlope",&cut_phiSlope);
    treeModuleTriplets->SetBranchAddress("cut_deta",&cut_deta);
    treeModuleTriplets->SetBranchAddress("cut_diff_dzdr",&cut_diff_dzdr);
    treeModuleTriplets->SetBranchAddress("cut_diff_dxdy",&cut_diff_dxdy);
    

    //Save module per module connection in the MM (because of the 1GB limit per buffer in ROOT)

    //std::cout<<"\n"<<"coucou"<<"\n"<<std::endl;

    int c = 0;
    for (int connection=0; connection<treeModuleTriplets->GetEntries(); connection++) {

        treeModuleTriplets->GetEntry(connection);
        
        std::vector<int long> triplet = {module1, module2, module3};

        //std::cout<<triplet[0]<<" "<<triplet[1]<<" "<<triplet[2]<<std::endl;
        
        //std::cout<<"occurence "<<occurence<<std::endl;
        //std::cout<<"# particles "<<event_id->size()<<std::endl;
        


        m_ModMap[ triplet ].occurence = occurence;
        m_ModMap[ triplet ].z0max_12 = z0max_12;
        m_ModMap[ triplet ].z0min_12 = z0min_12;
        m_ModMap[ triplet ].dphimax_12 = dphimax_12;
        m_ModMap[ triplet ].dphimin_12 = dphimin_12;
        m_ModMap[ triplet ].phiSlopemax_12 = phiSlopemax_12;
        m_ModMap[ triplet ].phiSlopemin_12 = phiSlopemin_12;
        m_ModMap[ triplet ].detamax_12 = detamax_12;
        m_ModMap[ triplet ].detamin_12 = detamin_12;
        m_ModMap[ triplet ].z0max_23 = z0max_23;
        m_ModMap[ triplet ].z0min_23 = z0min_23;
        m_ModMap[ triplet ].dphimax_23 = dphimax_23;
        m_ModMap[ triplet ].dphimin_23 = dphimin_23;
        m_ModMap[ triplet ].phiSlopemax_23 = phiSlopemax_23;
        m_ModMap[ triplet ].phiSlopemin_23 = phiSlopemin_23;
        m_ModMap[ triplet ].detamax_23 = detamax_23;
        m_ModMap[ triplet ].detamin_23 = detamin_23;
        m_ModMap[ triplet ].diff_dzdr_max = diff_dzdr_max;
        m_ModMap[ triplet ].diff_dzdr_min = diff_dzdr_min;
        m_ModMap[ triplet ].diff_dydx_max = diff_dydx_max;
        m_ModMap[ triplet ].diff_dydx_min = diff_dydx_min;
       

        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.event_id = *event_id;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.particle_id = *particle_id;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.subevent = *subevent; 
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.barcode = *barcode; 
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.N_SP = *N_SP;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.pdgID = *pdgID;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.eta = *eta;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.phi = *phi;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.pT = *pT;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.v_x = *v_x;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.v_y= *v_y;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.v_z= *v_z;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.cut_z0 = *cut_z0; 
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.cut_dphi = *cut_dphi;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.cut_phiSlope = *cut_phiSlope;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.cut_deta = *cut_deta;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.cut_diff_dzdr = *cut_diff_dzdr;
        m_ModMap[ triplet ].ModuleTriplet_particlesInfo.cut_diff_dxdy = *cut_diff_dxdy;
        
        //std::cout<<"### seen "<<event_id.size()<<" particles."<<std::endl;
        /*for(int i=0; i<event_id.size(); i++){
            std::cout<<barcode[i]<<std::endl;
        }
        */

        //c++;
        //if (c == 2) break;         
    }
    /*
    for (auto& ModuleTriplet : m_ModMap){

        std::cout<<ModuleTriplet.first[0]<<" "<<ModuleTriplet.first[1]<<" "<<ModuleTriplet.first[2]<<std::endl;
        std::cout<<"occurence "<<ModuleTriplet.second.occurence<<std::endl;
        std::cout<<"# particles "<<ModuleTriplet.second.ModuleTriplet_particlesInfo.event_id.size()<<std::endl;
    }
    */

    //std::cout<<"Read "<<m_ModMap.size()<<" connections in the MM."<<std::endl;

    return true;

}






