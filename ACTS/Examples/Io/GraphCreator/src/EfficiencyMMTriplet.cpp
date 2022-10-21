// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.


#include "ActsExamples/Io/GraphCreator/EfficiencyMMTriplet.hpp"
//#include "ActsExamples/Io/GraphCreator/EdgeFeatureUtil.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
//#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include "Acts/Utilities/Logger.hpp"
#include <iostream>
#include <fstream>

using namespace ActsExamples;


EfficiencyMMTriplet::EfficiencyMMTriplet(
				       const EfficiencyMMTriplet::Config& cfg, Acts::Logging::Level lvl)
  : m_cfg(cfg),
    m_logger(Acts::getDefaultLogger("EfficiencyMMTriplet", lvl))

{
    std::cout<<"#############"<<"\n"
            <<"Input options: "<<"\n"
            <<"  #module map = "<<m_cfg.inputModuleMap<<"\n"
            <<"  #min pT = "<<m_cfg.minPt<<"\n"
            <<"  #min Nhit = "<<m_cfg.minNHits<<"\n"
            <<"  #cut pdgId = "<<m_cfg.cutPdgId<<"\n"
            <<"  #Event id range = ["<<m_cfg.minEventId<<", "<<m_cfg.maxEventId<<"]"<<"\n"
            <<std::endl;
            

    
    if ( m_cfg.inputModuleMap.empty() ) {
        throw std::invalid_argument("Missing Module Map");
    }

    m_modMap.readTTree(m_cfg.inputModuleMap.c_str());

    ACTS_INFO("Number of module connections in module map: "<<m_modMap.Map().size());
}

EfficiencyMMTriplet::~EfficiencyMMTriplet(){
    //m_mmFile->Close();
}

std::string EfficiencyMMTriplet::name() const {  
    return "EfficiencyMMTriplet";
}

ProcessCode EfficiencyMMTriplet::write(const AlgorithmContext& ctx) {

    
    using HitsContainer = std::multimap<int long,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>;
    const auto& inputHits =ctx.eventStore.get<HitsContainer>("hits_PID");
    using PIDsContainer = std::multimap<int long,float>;
    const auto& inputParticles =ctx.eventStore.get<PIDsContainer>("PIDpt");
    using PIDsBarContainer = std::multimap<int long,int long>;
    const auto& inputParticleBarcode =ctx.eventStore.get<PIDsBarContainer>("PIDbarcode");
    using PIDspdgIdContainer = std::multimap<int long,int>;
    const auto& inputParticlepdg =ctx.eventStore.get<PIDspdgIdContainer>("PIDpdg");
    
    ModuleMapTriplet MM;

    int n_expected_edges = 0;
    int n_edges_inGraph = 0;

    std::map<std::string, int> origin_killedConnection;
    origin_killedConnection["dphi_12"] = 0;
    origin_killedConnection["dphi_23"] = 0;
    origin_killedConnection["z0_12"] = 0;
    origin_killedConnection["z0_23"] = 0;
    origin_killedConnection["deta_12"] = 0;
    origin_killedConnection["deta_23"] = 0;
    origin_killedConnection["phiSlope_12"] = 0;
    origin_killedConnection["phiSlope_23"] = 0;
    origin_killedConnection["diff_dzdr"] = 0;
    origin_killedConnection["diff_dydx"] = 0;
    
    //LOOP over particles container
    //=================================
    for (auto& particle : inputParticles) {

        // cut on pt
        //=================================
        if (particle.second<m_cfg.minPt) continue;
        
        // cut on barcode (ignore secondaries)
        //=================================
        auto barcode = makeRange(inputParticleBarcode.equal_range(particle.first));
        int long p_barcode=0;
        for(auto& b: barcode) p_barcode = b.second;

        if (p_barcode > 200000) continue;

        // Do we want to follow electron ?
        //=================================
        int long pdg =-1;
       if (m_cfg.cutPdgId != -1){
            auto pdgId = makeRange(inputParticlepdg.equal_range(particle.first));
            
            for(auto& id: pdgId) pdg = id.second;
            if (std::abs(pdg)==m_cfg.cutPdgId) continue;
        }

        // Preselection on number of hits (at least 2 hits)
        //=================================
        auto hits = makeRange(inputHits.equal_range(particle.first));
        if (hits.size() <2) continue; //remove particles leaving only one hit here (or no hit)

        //Split cluster management
        //=================================
        //it happens that two hits (or even more) belonging to the same particle are on the same module (i.e split clusters)
        // in that case, as the module map connect a module to another one, one of the hit is removed (the second)

        //sort the hits so that hit belonging to the same module are next to each other in the vector
        std::vector<ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation> vect_hits;
        for (auto& i : hits) vect_hits.push_back(i.second);

        // kill marginal particles
        if (std::abs(vect_hits[0].eta_particle)>4) continue;
        if ( std::sqrt(vect_hits[0].vx*vect_hits[0].vx + vect_hits[0].vy*vect_hits[0].vy) > 260) continue; // 260 mm

        //sort by module id to remove split SPs
        std::sort( vect_hits.begin( ), vect_hits.end( ),
        []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
            return a.athena_moduleId < b.athena_moduleId;
        } );

        //Not a clean way to do so
        //Keep only one hit if there is a split cluster: the one further away
        std::vector<size_t> m_iterator_to_delete;
        for (size_t i=0; i< vect_hits.size()-1 ;i++){
            if (vect_hits[i].athena_moduleId == vect_hits[i+1].athena_moduleId && i< vect_hits.size() -1){
                if (std::sqrt(vect_hits[i].x_v*vect_hits[i].x_v+vect_hits[i].y_v*vect_hits[i].y_v+vect_hits[i].z_v*vect_hits[i].z_v) > std::sqrt(vect_hits[i+1].x_v*vect_hits[i+1].x_v+vect_hits[i+1].y_v*vect_hits[i+1].y_v+vect_hits[i+1].z_v*vect_hits[i+1].z_v)){
                    m_iterator_to_delete.push_back(i+1);
                }else{
                    m_iterator_to_delete.push_back(i);
                }
            }
        }
        int offset =0;
        for (auto& it: m_iterator_to_delete){
            vect_hits.erase(vect_hits.begin()+it-offset);
            offset++;
        }
        m_iterator_to_delete.clear();

        //=================================
        //cut on number of hits
        if (vect_hits.size()<m_cfg.minNHits) continue;

        //=================================
        //sort hit
        std::sort( vect_hits.begin( ), vect_hits.end( ),
        []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
            return (std::sqrt(a.x_v*a.x_v+a.y_v*a.y_v+a.z_v*a.z_v) < std::sqrt(b.x_v*b.x_v+b.y_v*b.y_v+b.z_v*b.z_v));
        } );


        n_expected_edges += vect_hits.size()-1;
        //Loop over the SPs left by a particle
        for (size_t hi=1; hi<vect_hits.size()-1; hi++){
            
            size_t i1= hi-1 ;
            size_t i2= hi   ;
            size_t i3= hi+1 ;

            int long module1=vect_hits[i1].athena_moduleId;
            int long module2=vect_hits[i2].athena_moduleId;
            int long module3=vect_hits[i3].athena_moduleId;

            //std::cout<<module1<<" "<<module2<<" "<<module3<<std::endl;

            std::vector<int long> modTriple{module1,module2,module3};
            std::vector<std::pair<int,int>> known_edges;
            //Search for the triplet connection
            if( m_modMap.Map().find(modTriple) != m_modMap.Map().end() ){

                int N_particles = m_modMap.Mapy()[modTriple].ModuleTriplet_particlesInfo.event_id.size() ;
                int count_particles = 0;
                for (int i=0; i<N_particles; i++){

                    int event_id = m_modMap.Mapy()[modTriple].ModuleTriplet_particlesInfo.event_id[i];
                    if (event_id > m_cfg.maxEventId || event_id < m_cfg.minEventId) continue;
                    //std::cout<<event_id<<std::endl;
                    float pT = m_modMap.Mapy()[modTriple].ModuleTriplet_particlesInfo.pT[i];
                    int barcode = m_modMap.Mapy()[modTriple].ModuleTriplet_particlesInfo.barcode[i];
                    float eta = m_modMap.Mapy()[modTriple].ModuleTriplet_particlesInfo.eta[i];
                    float vx = m_modMap.Mapy()[modTriple].ModuleTriplet_particlesInfo.v_x[i];
                    float vy = m_modMap.Mapy()[modTriple].ModuleTriplet_particlesInfo.v_y[i];
                    float vr = std::sqrt(vx*vx + vy*vy);
                    int pdgID = m_modMap.Mapy()[modTriple].ModuleTriplet_particlesInfo.pdgID[i];
                    if ( !MM.pass_conference_cuts(pT, barcode, eta, vr, pdgID) ) continue;
                    count_particles ++ ;
                }

                // the connection does not exist with the considered cuts
                if (count_particles == 0) continue;

                //Here pass the connection

                //Check if pass geo cuts
                float x1 = vect_hits[i1].x;
                float y1 = vect_hits[i1].y;
                float z1 = vect_hits[i1].z;
                float x2 = vect_hits[i2].x;
                float y2 = vect_hits[i2].y;
                float z2 = vect_hits[i2].z;
                float x3 = vect_hits[i3].x;
                float y3 = vect_hits[i3].y;
                float z3 = vect_hits[i3].z;

                double deta_12 = Deta(x1,y1,z1,x2,y2,z2);
                double dphi_12 = Dphi(x1,y1,x2,y2);
                double phi_slope_12 = Phi_slope(x1,y1,x2,y2);
                double z0_12 = Z0(x1,y1,z1,x2,y2,z2);

                double deta_23 = Deta(x2,y2,z2,x3,y3,z3);
                double dphi_23 = Dphi(x2,y2,x3,y3);
                double phi_slope_23 = Phi_slope(x2,y2,x3,y3);
                double z0_23 = Z0(x2,y2,z2,x3,y3,z3);

                double diff_dzdr = DiffDzDr(x1, x2, x3, y1, y2, y3, z1, z2, z3);
                double diff_dydx = DiffDyDx(x1, x2, x3, y1, y2, y3);

                // edge 1 -> 2
                if (dphi_12 < m_modMap.Mapy()[modTriple].dphimin_12 || dphi_12 > m_modMap.Mapy()[modTriple].dphimax_12) {
                    origin_killedConnection["dphi_12"]++;
                    continue;
                }
                if( z0_12 < m_modMap.Mapy()[modTriple].z0min_12 || z0_12 > m_modMap.Mapy()[modTriple].z0max_12) {
                    origin_killedConnection["z0_12"]++;
                    continue;
                }
                if( deta_12 < m_modMap.Mapy()[modTriple].detamin_12 || deta_12 > m_modMap.Mapy()[modTriple].detamax_12) {
                    origin_killedConnection["deta_12"]++;
                    continue;
                }
                if( phi_slope_12 < m_modMap.Mapy()[modTriple].phiSlopemin_12 || phi_slope_12 > m_modMap.Mapy()[modTriple].phiSlopemax_12) {
                    origin_killedConnection["phiSlope_12"]++;
                    continue;
                }

                // edge 2 -> 3
                if (dphi_23 < m_modMap.Mapy()[modTriple].dphimin_23 || dphi_23 > m_modMap.Mapy()[modTriple].dphimax_23) {
                    origin_killedConnection["dphi_23"]++;
                    continue;
                }
                if( z0_23 < m_modMap.Mapy()[modTriple].z0min_23 || z0_23 > m_modMap.Mapy()[modTriple].z0max_23) {
                    origin_killedConnection["z0_23"]++;
                    continue;
                }
                if( deta_23 < m_modMap.Mapy()[modTriple].detamin_23 || deta_23 > m_modMap.Mapy()[modTriple].detamax_23) {
                    origin_killedConnection["deta_23"]++;
                    continue;
                }
                if( phi_slope_23 < m_modMap.Mapy()[modTriple].phiSlopemin_23 || phi_slope_23 > m_modMap.Mapy()[modTriple].phiSlopemax_23) {
                    origin_killedConnection["phiSlope_23"]++;
                    continue;
                }
                
                // triplet level cut
                if (diff_dzdr < m_modMap.Mapy()[modTriple].diff_dzdr_min || diff_dzdr > m_modMap.Mapy()[modTriple].diff_dzdr_max) {
                    origin_killedConnection["diff_dzdr"]++;
                    continue;
                }
                if (diff_dydx < m_modMap.Mapy()[modTriple].diff_dydx_min || diff_dydx > m_modMap.Mapy()[modTriple].diff_dydx_max) {
                    origin_killedConnection["diff_dydx"]++;
                    continue;
                }
                

                // pass all the cuts :)


                std::pair<int,int> edge1 = {vect_hits[i1].hit_id, vect_hits[i2].hit_id};
                std::pair<int,int> edge2 = {vect_hits[i2].hit_id, vect_hits[i3].hit_id};
                auto it1 = find(known_edges.begin(), known_edges.end(), edge1);
                auto it2 = find(known_edges.begin(), known_edges.end(), edge2);

                if (it1 == known_edges.end()) {
                    known_edges.push_back(edge1);
                     n_edges_inGraph ++;
                }
                if (it2 == known_edges.end()) {
                    known_edges.push_back(edge2);
                    n_edges_inGraph ++;
                }
   
            }
            //the triplet connection does not exist => does not mean that both edges of the triplet can't exist
            else{
                std::cout<<"No direct triplet found"<<std::endl;
            }
        }
    }


    std::cout<<"Expected edges = "<<n_expected_edges<<std::endl;
    std::cout<<"Edges in graphs = "<<n_edges_inGraph<<std::endl;



    std::cout<<"######### CUT KILLED CONNECTION summary"<<"\n"
             <<"dphi_12 = " <<origin_killedConnection["dphi_12"]<<"\n"
             <<"dphi_23 = " <<origin_killedConnection["dphi_23"]<<"\n"
             <<"z0_12 = " <<origin_killedConnection["z0_12"]<<"\n"
             <<"z0_23 = " <<origin_killedConnection["z0_23"]<<"\n"
             <<"deta_12 = " <<origin_killedConnection["deta_12"]<<"\n"
             <<"deta_23 = " <<origin_killedConnection["deta_23"]<<"\n"
             <<"phiSlope_12 = " <<origin_killedConnection["phiSlope_12"]<<"\n"
             <<"phiSlope_23 = " <<origin_killedConnection["phiSlope_23"]<<"\n"
             <<"diff_dzdr = " <<origin_killedConnection["diff_dzdr"]<<"\n"
             <<"diff_dydx = " <<origin_killedConnection["diff_dydx"]<<"\n"
             <<std::endl;


/*

    //LOOP OVER THE MODULE TRIPLET
    for (auto& ModuleTriplet : m_modMap->Map()){
        
        unsigned int long module1 = ModuleTriplet.first[0];
        unsigned int long module2 = ModuleTriplet.first[1];
        unsigned int long module3 = ModuleTriplet.first[2];

        auto hits1 = makeRange(inputHits.equal_range(module1));
        auto hits2 = makeRange(inputHits.equal_range(module2));
        auto hits3 = makeRange(inputHits.equal_range(module3));

        if ( (hits1.size()==0) || (hits2.size()==0) || (hits3.size()==0) ) continue;

        //loop over central SP
        for (auto& centralSP : hits2) {

            float x_centralSP = centralSP.second.x;
            float y_centralSP = centralSP.second.y;
            float z_centralSP = centralSP.second.z;

            std::vector<struct m_Links> vector_top_links;
            std::vector<struct m_Links> vector_bottom_links;

            for (auto& bottomSP : hits1) {

                float x_bottomSP = bottomSP.second.x;
                float y_bottomSP = bottomSP.second.y;
                float z_bottomSP = bottomSP.second.z;

                //if (centralSP.second.particle_id != bottomSP.second.particle_id ) continue;
                //applied cuts
                double dphi_bc = Dphi(x_bottomSP, y_bottomSP, x_centralSP, y_centralSP);
                if(( dphi_bc < ModuleTriplet.second.dphimin_12 || dphi_bc > ModuleTriplet.second.dphimax_12)) continue;

                double deta_bc = Deta(x_bottomSP, y_bottomSP, z_bottomSP, x_centralSP, y_centralSP, z_centralSP);
                if(( deta_bc < ModuleTriplet.second.detamin_12 || deta_bc > ModuleTriplet.second.detamax_12)) continue;

                double phi_slope_bc = Phi_slope(x_bottomSP, y_bottomSP, x_centralSP, y_centralSP);
                if(( phi_slope_bc < ModuleTriplet.second.phiSlopemin_12 || phi_slope_bc > ModuleTriplet.second.phiSlopemax_12)) continue;

                double z0_bc = Z0(x_bottomSP, y_bottomSP, z_bottomSP, x_centralSP, y_centralSP, z_centralSP);
                if(( z0_bc < ModuleTriplet.second.z0min_12 || z0_bc > ModuleTriplet.second.z0max_12)) continue;
                
                m_Links bottom_link;
                bottom_link.hitIds = bottomSP.second.hit_id;
                bottom_link.x = x_bottomSP;
                bottom_link.y = y_bottomSP;
                bottom_link.z = z_bottomSP;
                bottom_link.hitInfo = bottomSP.second;

                vector_bottom_links.push_back(bottom_link);
            }
            for (auto& topSP : hits3) {

                float x_topSP = topSP.second.x;
                float y_topSP = topSP.second.y;
                float z_topSP = topSP.second.z;
                //if (centralSP.second.particle_id != topSP.second.particle_id ) continue;
                //applied cuts
                double dphi_ct = Dphi(x_centralSP, y_centralSP, x_topSP, y_topSP);
                if(( dphi_ct < ModuleTriplet.second.dphimin_23 || dphi_ct > ModuleTriplet.second.dphimax_23)) continue;

                double deta_ct = Deta(x_centralSP, y_centralSP, z_centralSP, x_topSP , y_topSP, z_topSP);
                if(( deta_ct < ModuleTriplet.second.detamin_23 || deta_ct > ModuleTriplet.second.detamax_23)) continue;

                double phi_slope_ct = Phi_slope(x_centralSP, y_centralSP, x_topSP, y_topSP);
                if(( phi_slope_ct < ModuleTriplet.second.phiSlopemin_23 || phi_slope_ct > ModuleTriplet.second.phiSlopemax_23)) continue;

                double z0_ct = Z0(x_centralSP, y_centralSP, z_centralSP, x_topSP, y_topSP, z_topSP);
                if(( z0_ct < ModuleTriplet.second.z0min_23 || z0_ct > ModuleTriplet.second.z0max_23)) continue;
                
                m_Links top_link;
                top_link.hitIds = topSP.second.hit_id;
                top_link.x = x_topSP;
                top_link.y = y_topSP;
                top_link.z = z_topSP;
                top_link.hitInfo = topSP.second;

                vector_top_links.push_back(top_link);
            }

            
            //loop over list of bottom hits
            for (auto& b_hits: vector_bottom_links){
                //loop over list of top hits
                for (auto& t_hits: vector_top_links){

                    
                    double diff_dzdr = DiffDzDr(b_hits.x, x_centralSP, t_hits.x, b_hits.y, y_centralSP, t_hits.y, b_hits.z, z_centralSP, t_hits.z);
                    if (( diff_dzdr < ModuleTriplet.second.diff_dzdr_min) || (diff_dzdr > ModuleTriplet.second.diff_dzdr_max)) continue;

                    double diff_dydx = DiffDyDx(b_hits.x,x_centralSP, t_hits.x, b_hits.y, y_centralSP, t_hits.y);
                    if(( diff_dydx < ModuleTriplet.second.diff_dydx_min) || (diff_dydx > ModuleTriplet.second.diff_dydx_max)) continue;
                    
                    ////Is hit1 to hit2 a true edges ??
                    auto hb = b_hits.hitInfo;
                    auto ht = t_hits.hitInfo;
                    
                    if (centralSP.second.particle_id == hb.particle_id){// && centralSP.second.subevent !=0){

                        // kill marginal particles
                        if (std::abs(centralSP.second.eta_particle)>4) continue;
                        if ( std::sqrt(centralSP.second.vx*centralSP.second.vx + centralSP.second.vy*centralSP.second.vy) > 260) continue; // 260 mm


                        auto v_hits = makeRange(inputPartHits.equal_range(centralSP.second.particle_id));
                        for (auto& hits: v_hits){
                            if (hits.second.size()<3) break;
                            for (size_t hh=0; hh<hits.second.size()-1;hh++){
                                auto it1=hh;
                                auto it2=hh+1;
                                //There is a possibility that two successives hits of a particles are on the same silicon module,du to clustering effect.
                                //In such case, one must be carefull of how to flag a connection as true as the module map only connect one module to another one.
                                //Taken A->B->C->D four hits of a particle, with B and C on the same module, the true connection must be:
                                //A->B
                                //B->D  
                                if (hits.second[it1].athena_moduleId == hits.second[it2].athena_moduleId) { //check if hits are on the same modules
                                    //two successives hits are indeed on the same module
                                    //find that B and C are on the same module
                                    it2 = hh+2;  
                                    //let's check if the edge seen is made of B and D
                                    if (hits.second[it1].hit_id == hb.hit_id && hits.second[it2].hit_id == centralSP.second.hit_id) {
                                        if (hits.second.size() -1 < minNHits) break; //in that case we need to be sure that by removing C the particle still leave 3 hits in the detector
                                        
                                        if (hb.pt_particle >= minPt && hb.barcode<200000 && m_cfg.cutPdgId == -1) {
                                            std::pair<int,int> pair1 = std::make_pair(hb.hit_id,centralSP.second.hit_id);
                                            auto edge1_found = map_true_edge.find(pair1);
                                            if (edge1_found == map_true_edge.end()) {
                                                m_n_edges_pass++;
                                                map_true_edge.insert(std::pair< std::pair<int,int>,int>(pair1,map_true_edge.size()));
                                                th1d_pt_pass -> Fill(hits.second[it2].pt_particle);
                                                th1d_eta_pass -> Fill(hits.second[it2].eta_particle);
                                                th2d_r_z_pass ->Fill(hits.second[it1].z, std::sqrt(hits.second[it1].x * hits.second[it1].x +  hits.second[it1].y * hits.second[it1].y));
                                            }

                                        }
                                        else if (hb.pt_particle >= minPt && hb.barcode<200000 && m_cfg.cutPdgId == std::abs(hb.particle_pdgId) ) {
                                            std::pair<int,int> pair1 = std::make_pair(hb.hit_id,centralSP.second.hit_id);
                                            auto edge1_found = map_true_edge.find(pair1);
                                            if (edge1_found == map_true_edge.end()) {
                                                //std::cout<<hb.pt_particle<<" "<<centralSP.second.particle_pdgId<<" "<<hb.hit_id<<" "<<centralSP.second.hit_id<<std::endl;
                                                m_n_edges_pass++;
                                                map_true_edge.insert(std::pair< std::pair<int,int>,int>(pair1,map_true_edge.size()));
                                                th1d_pt_pass -> Fill(hits.second[it2].pt_particle);
                                                th1d_eta_pass -> Fill(hits.second[it2].eta_particle);
                                                th2d_r_z_pass ->Fill(hits.second[it1].z, std::sqrt(hits.second[it1].x * hits.second[it1].x +  hits.second[it1].y * hits.second[it1].y));
                                            }
                                        }
                                        break;
                                    }
                                }
                                //check standard successives hits on differents modules
                                else if (hits.second[it1].hit_id == hb.hit_id && hits.second[it2].hit_id == centralSP.second.hit_id) {
                                    if (hb.pt_particle >= minPt && hb.barcode<200000 && m_cfg.cutPdgId == -1) {

                                        std::pair<int,int> pair1 = std::make_pair(hb.hit_id,centralSP.second.hit_id);
                                        auto edge1_found = map_true_edge.find(pair1);
                                        if (edge1_found == map_true_edge.end()) {
                                            m_n_edges_pass++;
                                            map_true_edge.insert(std::pair< std::pair<int,int>,int>(pair1,map_true_edge.size()));
                                            th1d_pt_pass -> Fill(hits.second[it2].pt_particle);
                                            th1d_eta_pass -> Fill(hits.second[it2].eta_particle);
                                            th2d_r_z_pass ->Fill(hits.second[it1].z, std::sqrt(hits.second[it1].x * hits.second[it1].x +  hits.second[it1].y * hits.second[it1].y));
                                        }
                                        
                                    }else if (hb.pt_particle >= minPt && hb.barcode<200000 && m_cfg.cutPdgId == std::abs(hb.particle_pdgId) ) {
                                            std::pair<int,int> pair1 = std::make_pair(hb.hit_id,centralSP.second.hit_id);
                                            auto edge1_found = map_true_edge.find(pair1);
                                            if (edge1_found == map_true_edge.end()) {
                                                //std::cout<<hb.pt_particle<<" "<<centralSP.second.particle_pdgId<<" "<<hb.hit_id<<" "<<centralSP.second.hit_id<<std::endl;
                                                m_n_edges_pass++;
                                                map_true_edge.insert(std::pair< std::pair<int,int>,int>(pair1,map_true_edge.size()));
                                                th1d_pt_pass -> Fill(hits.second[it2].pt_particle);
                                                th1d_eta_pass -> Fill(hits.second[it2].eta_particle);
                                                th2d_r_z_pass ->Fill(hits.second[it1].z, std::sqrt(hits.second[it1].x * hits.second[it1].x +  hits.second[it1].y * hits.second[it1].y));
                                            }
                                        }
                                    break;
                                }
                            }
                        }  
                    }  //end loop search for true edges

                    ////Is hit2 to hit3 a true edges ??
                    
                    if (ht.particle_id == centralSP.second.particle_id){// && centralSP.second.subevent !=0){
                        
                        // kill marginal particles
                        if (std::abs(centralSP.second.eta_particle)>4) continue;
                        if ( std::sqrt(centralSP.second.vx*centralSP.second.vx + centralSP.second.vy*centralSP.second.vy) > 260) continue; // 260 mm

                        auto v_hits = makeRange(inputPartHits.equal_range(ht.particle_id));
                        for (auto& hits: v_hits){
                            if (hits.second.size()<3) break;
                            for (size_t hh=0; hh<hits.second.size()-1;hh++){
                                auto it1=hh;
                                auto it2=hh+1;
                                //There is a possibility that two successives hits of a particles are on the same silicon module,du to clustering effect.
                                //In such case, one must be carefull of how to flag a connection as true as the module map only connect one module to another one.
                                //Taken A->B->C->D four hits of a particle, with B and C on the same module, the true connection must be:
                                //A->B
                                //B->D  
                                if (hits.second[it1].athena_moduleId == hits.second[it2].athena_moduleId) { //check if hits are on the same modules
                                    //two successives hits are indeed on the same module
                                    //find that B and C are on the same module
                                    it2 = hh+2;  
                                    //let's check if the edge seen is made of B and D
                                    if (hits.second[it1].hit_id == centralSP.second.hit_id && hits.second[it2].hit_id == ht.hit_id) {
                                        if (hits.second.size() -1 < minNHits) break; //in that case we need to be sure that by removing C the particle still leave 3 hits in the detector
                                        if (ht.pt_particle >= minPt   && ht.barcode<200000 && m_cfg.cutPdgId == -1) {
                                            
                                            std::pair<int,int> pair1 = std::make_pair(centralSP.second.hit_id, ht.hit_id);
                                            auto edge1_found = map_true_edge.find(pair1);
                                            if (edge1_found == map_true_edge.end()) {
                                                m_n_edges_pass++;
                                                map_true_edge.insert(std::pair< std::pair<int,int>,int>(pair1,map_true_edge.size()));
                                                th1d_pt_pass -> Fill(hits.second[it2].pt_particle);
                                                th1d_eta_pass -> Fill(hits.second[it2].eta_particle);
                                                th2d_r_z_pass ->Fill(hits.second[it1].z, std::sqrt(hits.second[it1].x * hits.second[it1].x +  hits.second[it1].y * hits.second[it1].y));
                                            }
                                        }else if (ht.pt_particle >= minPt && ht.barcode<200000 && m_cfg.cutPdgId == std::abs(ht.particle_pdgId) ) {
                                            std::pair<int,int> pair1 = std::make_pair(centralSP.second.hit_id, ht.hit_id);
                                            auto edge1_found = map_true_edge.find(pair1);
                                            if (edge1_found == map_true_edge.end()) {
                                                m_n_edges_pass++;
                                                //std::cout<<ht.pt_particle<<" "<<centralSP.second.particle_pdgId<<" "<<centralSP.second.hit_id<<" "<<ht.hit_id<<std::endl;
                                                map_true_edge.insert(std::pair< std::pair<int,int>,int>(pair1,map_true_edge.size()));
                                                th1d_pt_pass -> Fill(hits.second[it2].pt_particle);
                                                th1d_eta_pass -> Fill(hits.second[it2].eta_particle);
                                                th2d_r_z_pass ->Fill(hits.second[it1].z, std::sqrt(hits.second[it1].x * hits.second[it1].x +  hits.second[it1].y * hits.second[it1].y));
                                            }
                                        }
                                        break;
                                    }
                                }
                                //check standard successives hits on differents modules
                                else if (hits.second[it1].hit_id == centralSP.second.hit_id && hits.second[it2].hit_id == ht.hit_id) {
                                    if (ht.pt_particle >= minPt && ht.barcode<200000 && m_cfg.cutPdgId == -1) {
                                        
                                        std::pair<int,int> pair1 = std::make_pair(centralSP.second.hit_id, ht.hit_id);
                                        auto edge1_found = map_true_edge.find(pair1);
                                        if (edge1_found == map_true_edge.end()) {
                                            m_n_edges_pass++;
                                            map_true_edge.insert(std::pair< std::pair<int,int>,int>(pair1,map_true_edge.size()));
                                            th1d_pt_pass -> Fill(hits.second[it2].pt_particle);
                                            th1d_eta_pass -> Fill(hits.second[it2].eta_particle);
                                            th2d_r_z_pass ->Fill(hits.second[it1].z, std::sqrt(hits.second[it1].x * hits.second[it1].x +  hits.second[it1].y * hits.second[it1].y));
                                        }
                                        
                                    }else if (ht.pt_particle >= minPt && ht.barcode<200000 && m_cfg.cutPdgId == std::abs(ht.particle_pdgId) ) {
                                            std::pair<int,int> pair1 = std::make_pair(centralSP.second.hit_id, ht.hit_id);
                                            auto edge1_found = map_true_edge.find(pair1);
                                            if (edge1_found == map_true_edge.end()) {
                                                //std::cout<<ht.pt_particle<<" "<<ht.particle_pdgId<<" "<<centralSP.second.hit_id<<" "<<ht.hit_id<<std::endl;
                                                m_n_edges_pass++;
                                                map_true_edge.insert(std::pair< std::pair<int,int>,int>(pair1,map_true_edge.size()));
                                                th1d_pt_pass -> Fill(hits.second[it2].pt_particle);
                                                th1d_eta_pass -> Fill(hits.second[it2].eta_particle);
                                                th2d_r_z_pass ->Fill(hits.second[it1].z, std::sqrt(hits.second[it1].x * hits.second[it1].x +  hits.second[it1].y * hits.second[it1].y));
                                            }
                                        }
                                    break;
                                }
                            }
                        }  
                    }  //end loop search for true edges
                } //emd loop over top links
            }   //end loop over bottom links
        } //end central SP loop
        //break;
    } // end loop over module triplet
    //std::cout<<"There are "<<map_true_edge.size()<<" TRUE edges."<<std::endl;
    m_TrueEdges_pass[ctx.eventNumber] = map_true_edge.size();
    */
    return ProcessCode::SUCCESS;  
}


ProcessCode EfficiencyMMTriplet::endRun() {

    /*
    for(int i=1; i<2000; i++) {
        m_n_edges_pass += m_TrueEdges_pass[i];
        m_n_edges_true += m_WaitedTrueEdges[i];
    }
    */
    /*
    ACTS_INFO("--------------------------------------------------------------------------------------");  
    ACTS_INFO("Number of module connections in module map                              : "<<m_modMap->Map().size());
    ACTS_INFO("True edges in the events                                                : "<<m_n_edges_true);
    ACTS_INFO("True edges corresponding to a module connection in the MM               : "<<m_n_edges_inMM);  
    ACTS_INFO("True edges corresponding to a module connection not in the MM           : "<<m_n_edges_notInMM);  
    ACTS_INFO("True edges passing the preselection (in the MM + pass the cuts)         : "<<m_n_edges_pass);
    ACTS_INFO("True edges rejected by the preselection (in the MM but rejected by cuts): "<<m_n_edges_fail);
    ACTS_INFO("Module Map efficiency                                                   : "<<((float)m_n_edges_pass)/m_n_edges_true);
    ACTS_INFO("--------------------------------------------------------------------------------------"); 

    auto path_RootFile = joinPaths(m_cfg.outputDir,m_cfg.outputRootName);// "MMefficiency_on1000to2000.root");
    m_RootFile_MMefficiency = TFile::Open(path_RootFile.c_str(), "RECREATE");

    m_RootFile_MMefficiency->cd();
    th1d_pt -> Write();
    th1d_eta -> Write();
    th2d_r_z  -> Write();
    //th1d_phi -> Write();
    //th1d_pt_zoom -> Write();
    th1d_pt_pass -> Write();
    th1d_eta_pass -> Write();
    th2d_r_z_pass->Write();

   // th1d_phi_pass -> Write();
    
    //th1d_pt_zoom_pass -> Write();
    //th1d_pt_connection -> Write();
    //th1d_eta_connection -> Write();
    //th1d_phi_connection -> Write();
    //th1d_pt_zoom_connection -> Write();
    //th2d_z_r_Notpass -> Write();
    //th2d_z_r_UnknowConnections -> Write();
    //th2d_x_y_Notpass -> Write();
    //th2d_x_y_UnknowConnections -> Write();
    

    m_RootFile_MMefficiency->Close();
*/
  return ProcessCode::SUCCESS;
}
