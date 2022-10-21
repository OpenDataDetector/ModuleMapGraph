// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/PerEdgePerformances.hpp"
#include "ActsExamples/Io/GraphCreator/EdgeFeatureUtil.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/EventData/Index.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/EventData/SimParticle.hpp"
#include <Acts/Geometry/TrackingVolume.hpp>
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "Acts/Utilities/Logger.hpp"
#include <boost/bimap.hpp>
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <limits>

using namespace ActsExamples;

PerEdgePerformances::PerEdgePerformances(
    const PerEdgePerformances::Config& cfg, Acts::Logging::Level lvl)
    : m_cfg(cfg),
    //m_world(nullptr),
    m_logger(Acts::getDefaultLogger("PerEdgePerformances", lvl))
{

    Float_t ptBin[28]  = {0.,1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,15.,20.,40.,100.};
    for(int i=0; i<n_event; i++) {

        std::vector<int> init;
        m_results_threading[i] = init;

        std::ostringstream oss;
        oss << i;
        TString second(oss.str());

        TString all_th1d_pt_solution(th1d_pt_string_solution);
        all_th1d_pt_solution +=second;
        th1d_pt_solution[i]=TH1D(all_th1d_pt_solution,  " ",14,ptBin);

        TString all_th1d_pt_solutionEtaInf2(th1d_pt_string_solutionEtaInf2);
        all_th1d_pt_solutionEtaInf2 +=second;
        th1d_pt_solutionEtaInf2[i]=TH1D(all_th1d_pt_solutionEtaInf2,  " ",14,ptBin);

        TString all_th1d_pt_solutionEtaSup2(th1d_pt_string_solutionEtaSup2);
        all_th1d_pt_solutionEtaSup2 +=second;
        th1d_pt_solutionEtaSup2[i]=TH1D(all_th1d_pt_solutionEtaSup2,  " ",14,ptBin);

        TString all_th1d_eta_solution(th1d_eta_string_solution);
        all_th1d_eta_solution +=second;
        th1d_eta_solution[i]=TH1D(all_th1d_eta_solution,  " ",40,-4,4);

        TString all_th1d_phi_solution(th1d_phi_string_solution);
        all_th1d_phi_solution +=second;
        th1d_phi_solution[i]=TH1D(all_th1d_phi_solution,  " ",70,-3.5,3.5);

        TString all_th1d_r_solution(th1d_r_string_solution);
        all_th1d_r_solution +=second;
        th1d_r_solution[i]=TH1D(all_th1d_r_solution,  " ",100,0,1000);


        TString all_th1d_pt_predicted(th1d_pt_string_predicted);
        all_th1d_pt_predicted +=second;
        th1d_pt_predicted[i]=TH1D(all_th1d_pt_predicted,  " ",14,ptBin);

        TString all_th1d_pt_predictedEtaInf2(th1d_pt_string_predictedEtaInf2);
        all_th1d_pt_predictedEtaInf2 +=second;
        th1d_pt_predictedEtaInf2[i]=TH1D(all_th1d_pt_predictedEtaInf2,  " ",14,ptBin);

        TString all_th1d_pt_predictedEtaSup2(th1d_pt_string_predictedEtaSup2);
        all_th1d_pt_predictedEtaSup2 +=second;
        th1d_pt_predictedEtaSup2[i]=TH1D(all_th1d_pt_predictedEtaSup2,  " ",14,ptBin);




        TString all_th1d_eta_predicted(th1d_eta_string_predicted);
        all_th1d_eta_predicted +=second;
        th1d_eta_predicted[i]=TH1D(all_th1d_eta_predicted,  " ",40,-4,4);

        TString all_th1d_phi_predicted(th1d_phi_string_predicted);
        all_th1d_phi_predicted +=second;
        th1d_phi_predicted[i]=TH1D(all_th1d_phi_predicted,  " ",70,-3.5,3.5);

        TString all_th1d_r_predicted(th1d_r_string_predicted);
        all_th1d_r_predicted +=second;
        th1d_r_predicted[i]=TH1D(all_th1d_r_predicted,  " ",100,0,1000);

        TString all_th1d_eta_predictedFP(th1d_eta_string_predictedFP);
        all_th1d_eta_predictedFP +=second;
        th1d_eta_predictedFP[i]=TH1D(all_th1d_eta_predictedFP,  " ",40,-4,4);

        TString all_th1d_phi_predictedFP(th1d_phi_string_predictedFP);
        all_th1d_phi_predictedFP +=second;
        th1d_phi_predictedFP[i]=TH1D(all_th1d_phi_predictedFP,  " ",70,-3.5,3.5);

        TString all_th1d_r_predictedFP(th1d_r_string_predictedFP);
        all_th1d_r_predictedFP +=second;
        th1d_r_predictedFP[i]=TH1D(all_th1d_r_predictedFP,  " ",100,0,1000);

        TString all_th1d_solution_score(th1d_solution_score_string);
        all_th1d_solution_score +=second;
        th1d_solution_score[i]=TH1D(all_th1d_solution_score,  " ",100,0,1);

        TString all_th1d_fake_score(th1d_fake_score_string);
        all_th1d_fake_score +=second;
        th1d_fake_score[i]=TH1D(all_th1d_fake_score,  " ",100,0,1);

        TString all_th1d_TPR(th1d_TPR_string);
        all_th1d_TPR +=second;
        th1d_TPR[i]=TH1D(all_th1d_TPR,  " ",10000,0,1);

        TString all_th1d_FPR(th1d_FPR_string);
        all_th1d_FPR +=second;
        th1d_FPR[i]=TH1D(all_th1d_FPR,  " ",10000,0,1);


        TString all_th1d_masked_score(th1d_masked_score_string);
        all_th1d_masked_score +=second;
        th1d_masked_score[i]=TH1D(all_th1d_masked_score,  " ",100,0,1);

        TString all_th2d_r_vs_z_predictedFP(th2d_r_vs_z_string_predictedFP);
        all_th2d_r_vs_z_predictedFP +=second;
        th2d_r_vs_z_predictedFP[i]=TH2D(all_th2d_r_vs_z_predictedFP, " ",300,-3000,3000,140,0,1400);

        TString all_th2d_r_vs_z_predicted(th2d_r_vs_z_string_predicted);
        all_th2d_r_vs_z_predicted +=second;
        th2d_r_vs_z_predicted[i]=TH2D(all_th2d_r_vs_z_predicted, " ",300,-3000,3000,140,0,1400);

        TString all_th2d_r_vs_z_solution(th2d_r_vs_z_string_solution);
        all_th2d_r_vs_z_solution +=second;
        th2d_r_vs_z_solution[i]=TH2D(all_th2d_r_vs_z_solution, " ",300,-3000,3000,140,0,1400);

        TString all_th2d_phi_vs_z_predictedFP(th2d_phi_vs_z_string_predictedFP);
        all_th2d_phi_vs_z_predictedFP +=second;
        th2d_phi_vs_z_predictedFP[i]=TH2D(all_th2d_phi_vs_z_predictedFP, " ",300,-3000,3000,70,-3.5,3.5);

        TString all_th2d_phi_vs_z_predicted(th2d_phi_vs_z_string_predicted);
        all_th2d_phi_vs_z_predicted +=second;
        th2d_phi_vs_z_predicted[i]=TH2D(all_th2d_phi_vs_z_predicted, " ",300,-3000,3000,70,-3.5,3.5);

        TString all_th2d_phi_vs_z_solution(th2d_phi_vs_z_string_solution);
        all_th2d_phi_vs_z_solution +=second;
        th2d_phi_vs_z_solution[i]=TH2D(all_th2d_phi_vs_z_solution, " ",300,-3000,3000,70,-3.5,3.5);


        TString all_th2d_pt_vs_eta_predicted(th2d_pt_vs_eta_string_predicted);
        all_th2d_pt_vs_eta_predicted +=second;
        th2d_pt_vs_eta_predicted[i]=TH2D(all_th2d_pt_vs_eta_predicted, " ",40,-4,4,100,0,200);

        TString all_th2d_pt_vs_eta_solution(th2d_pt_vs_eta_string_solution);
        all_th2d_pt_vs_eta_solution +=second;
        th2d_pt_vs_eta_solution[i]=TH2D(all_th2d_pt_vs_eta_solution, " ",40,-4,4,100,0,200);


  }
  

  //th2d_r_z_dropBin = new TH2D("dropBin","dropBin",300,-3000,3000,140,0,1400);

}


std::string PerEdgePerformances::name() const {
    return "PerEdgePerformances";
}

bool PerEdgePerformances::is_target_particles(const AlgorithmContext& ctx, int long PID, float pt){

    
    //cut pt
    if (pt < 1) return false;
    
    //cut barcode
    using PIDsBarContainer = std::multimap<int long,int long>;
    const auto& inputParticleBarcode =ctx.eventStore.get<PIDsBarContainer>("PIDbarcode");
    auto barcode = makeRange(inputParticleBarcode.equal_range(PID));
    int long p_barcode=0;
    for(auto& b: barcode) p_barcode = b.second;
    if (p_barcode > 200000) return false;
    
    //cut electrons
    using PIDspdgIdContainer = std::multimap<int long,int>;
    const auto& inputParticlepdg =ctx.eventStore.get<PIDspdgIdContainer>("PIDpdg");
    auto pdgId = makeRange(inputParticlepdg.equal_range(PID));
    int long pdg =-1;
    for(auto& id: pdgId) pdg = id.second;
    if (std::abs(pdg)==11) return false;
    
    /*
    //cut nhits
    using HitsContainerPID = std::multimap<int long,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>;
    const auto& inputHitsPID =ctx.eventStore.get<HitsContainerPID>("hits_PID");

    auto hits = makeRange(inputHitsPID.equal_range(PID));
    if (hits.size() <2) return false; 
    
    // sort the hits of these particles per geoID
    std::vector<ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation> vect_hits;
    for (auto& i : hits) vect_hits.push_back(i.second);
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
    if (vect_hits.size()< 3 ) return false; 
    */
    return true;

}

bool PerEdgePerformances::is_non_target_particles(const AlgorithmContext& ctx, int long PID, float pt){

    //std::cout<<"1"<<std::endl;
    //cut electrons
    using PIDspdgIdContainer = std::multimap<int long,int>;
    const auto& inputParticlepdg =ctx.eventStore.get<PIDspdgIdContainer>("PIDpdg");
    auto pdgId = makeRange(inputParticlepdg.equal_range(PID));
    int long pdg =-1;
    for(auto& id: pdgId) pdg = id.second;
    if (std::abs(pdg)==11) return false;

    //std::cout<<"2"<<std::endl;
    //cut barcode
    using PIDsBarContainer = std::multimap<int long,int long>;
    const auto& inputParticleBarcode =ctx.eventStore.get<PIDsBarContainer>("PIDbarcode");
    auto barcode = makeRange(inputParticleBarcode.equal_range(PID));
    int long p_barcode=0;
    for(auto& b: barcode) p_barcode = b.second;
    //std::cout<<"3"<<std::endl;
    //cut nhits

    /*
    using HitsContainerPID = std::multimap<int long,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>;
    const auto& inputHitsPID =ctx.eventStore.get<HitsContainerPID>("hits_PID");

    auto hits = makeRange(inputHitsPID.equal_range(PID));
    if (hits.size() <2) return false; 
    //std::cout<<"4"<<std::endl;
    // sort the hits of these particles per geoID
    std::vector<ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation> vect_hits;
    for (auto& i : hits) vect_hits.push_back(i.second);
    std::sort( vect_hits.begin( ), vect_hits.end( ),
    []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
        return a.athena_moduleId < b.athena_moduleId;
    } );
    //std::cout<<"5"<<std::endl;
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
    //std::cout<<"6"<<std::endl;
    int offset =0;
    for (auto& it: m_iterator_to_delete){
        vect_hits.erase(vect_hits.begin()+it-offset);
        offset++;
    }
    m_iterator_to_delete.clear();
    //std::cout<<"7"<<std::endl;
    //=================================
    //cut on number of hits
    if (vect_hits.size()< 3 ) return false;
    */

    //std::cout<<"8 "<<p_barcode<<" "<<pt<<std::endl;
    if ( p_barcode < 200000 && pt >= 1) return false;
    //std::cout<<"coucou"<<std::endl;
    return true;

}

bool PerEdgePerformances::is_ghost(const AlgorithmContext& ctx, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation source, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation target){
    /* ghost is when one of the two clusters of a STRIP SP is associated to a particle
    */
    int long PID_study = -1;

    if (source.particle_id == 0 && source.hardware!="PIXEL") PID_study = target.particle_id;
    else if (target.particle_id == 0 && target.hardware!="PIXEL") PID_study = source.particle_id;


    if (PID_study == -1) return false; //PID = 0 is in PIXEL so no ghost

    if (source.particle_id == 0 && (source.particle_id_1 == PID_study || source.particle_id_2 == PID_study) ){
        return true;
    }else if (target.particle_id == 0 && (target.particle_id_1 == PID_study || target.particle_id_2 == PID_study) ){
        return true;
    }else{
        return false;
    }
}

bool PerEdgePerformances::is_SuperNon_target_particles(const AlgorithmContext& ctx, int long PID, float radius, float eta){
    

    if (radius > 260 ) return true;

    if ( std::abs(eta) > 4) return true;

    using HitsContainerPID = std::multimap<int long,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>;
    const auto& inputHitsPID =ctx.eventStore.get<HitsContainerPID>("hits_PID");

    auto hits = makeRange(inputHitsPID.equal_range(PID));
    if (hits.size() <2) return false; 
    //std::cout<<"4"<<std::endl;
    // sort the hits of these particles per geoID
    std::vector<ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation> vect_hits;
    for (auto& i : hits) vect_hits.push_back(i.second);
    std::sort( vect_hits.begin( ), vect_hits.end( ),
    []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
        return a.athena_moduleId < b.athena_moduleId;
    } );
    //std::cout<<"5"<<std::endl;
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
    //std::cout<<"6"<<std::endl;
    int offset =0;
    for (auto& it: m_iterator_to_delete){
        vect_hits.erase(vect_hits.begin()+it-offset);
        offset++;
    }
    m_iterator_to_delete.clear();

    if (vect_hits.size()< 3 ) return true;

    return false;
}

ProcessCode PerEdgePerformances::write(const AlgorithmContext& ctx) {

    //Get graph container in event store
    using PredictedGraphsContainer = std::multimap<int,ActsExamples::GraphsReader::Graph>;
    const auto& PredictedGraphs =ctx.eventStore.get<PredictedGraphsContainer>("predictedGraphs");
    //Get hits container in event store
    using HitsContainer = std::multimap<int,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>;
    const auto& inputHits =ctx.eventStore.get<HitsContainer>("Hits");
   
    using Graph = ActsExamples::GraphsReader::Graph;

    Graph G;
    for (PredictedGraphsContainer::const_iterator it= PredictedGraphs.begin(); it != PredictedGraphs.end(); ++it) {
        G=it->second;
    } //one graph per event


    /*
    Graph::vertex_iterator v, vend; //vertex iterator
    for (boost::tie(v, vend) = vertices(G); v != vend; ++v) {
        std::cout<<G[*v].hit_id<<" "<<G[*v].eta<<" "<<G[*v].r<<" "<<G[*v].phi<<" "<<G[*v].z<<std::endl;
    }
    */


    Graph::edge_iterator e, eend; //vertex iterator

    int n_fake = 0;

    int n_jump_target_particle = 0;
    int n_jump_noTarget_particle = 0;
    int n_is_edge_ghost = 0;
    int n_is_ghost_target = 0;
    int n_is_ghost_Notarget = 0;
    int n_is_particle_cut = 0;
    int n_is_electron = 0;
    int n_ghost_electron = 0;
    int n_is_ghost_CutParticle=0;
    //detailed study of fake edges
    /*
    for (boost::tie(e, eend) = edges(G); e != eend; ++e) {
        
        //STEP 1: applied the cut on then edge score
        if (G[*e].prediction < 0.5) continue;
        // only fake study: remove true and masked edges
        if (G[*e].solution == 1 || G[*e].mask == 0) continue;

        n_fake++;

        //retrieve the information of both SPs
        auto hitInfoSource = makeRange(inputHits.equal_range(G[boost::source(*e,G)].hit_id));
        auto hitInfoDestination = makeRange(inputHits.equal_range(G[boost::target(*e,G)].hit_id));
        // Node can be shared SP, so we loop over
        // We want to look for a "jump" edge, where the edge link two SP of the same particle, but not successive SP.
        bool jump_target_particle = false;
        bool jump_noTarget_particle = false;
        bool is_edge_ghost = false;
        bool is_ghost_target = false;
        bool is_ghost_Notarget = false;
        bool is_ghost_CutParticle = false;
        bool is_particle_cut = false;
        bool is_electron = false;
        bool ghost_electron = false;

        for(auto source: hitInfoSource){
            for (auto destination: hitInfoDestination){
                if (source.second.particle_id ==0 && destination.second.particle_id==0) continue; // bad link

                if ( source.second.particle_id ==0 || destination.second.particle_id==0) { // could be link to ghost
                    //look for ghost
                    is_edge_ghost = is_ghost(ctx, source.second, destination.second);
                    if (is_edge_ghost){
                        n_is_edge_ghost++;
                        is_edge_ghost=false;
                        if (source.second.particle_id ==0){

                            is_ghost_target = is_target_particles(ctx, destination.second.particle_id, destination.second.pt_particle);
                            is_ghost_Notarget = is_non_target_particles(ctx, destination.second.particle_id, destination.second.pt_particle);
                            if (std::abs(destination.second.pdgId) == 11) ghost_electron = true;
                            is_ghost_CutParticle = is_SuperNon_target_particles(ctx,destination.second.particle_id, std::sqrt(destination.second.vx*destination.second.vx + destination.second.vy*destination.second.vy), destination.second.eta_particle);

                        }else{

                            is_ghost_target = is_target_particles(ctx, source.second.particle_id, source.second.pt_particle);
                            is_ghost_Notarget = is_non_target_particles(ctx, source.second.particle_id, source.second.pt_particle);
                            if (std::abs(source.second.pdgId) == 11) ghost_electron = true;
                            is_ghost_CutParticle = is_SuperNon_target_particles(ctx,source.second.particle_id, std::sqrt(source.second.vx*source.second.vx + source.second.vy*source.second.vy), source.second.eta_particle);
                        }
                    }
                    
                    continue; 
                }

                if ( source.second.particle_id != destination.second.particle_id) continue;

                if (std::abs( source.second.pdgId ) == 11) is_electron=true;

                else if (is_SuperNon_target_particles(ctx,source.second.particle_id, std::sqrt(source.second.vx*source.second.vx + source.second.vy*source.second.vy), source.second.eta_particle)){
                    is_particle_cut=true;
                }

                else if (is_target_particles(ctx, source.second.particle_id, source.second.pt_particle) && 
                    is_target_particles(ctx, destination.second.particle_id, destination.second.pt_particle)){
                        jump_target_particle = true;
                }
                else if (is_non_target_particles(ctx, source.second.particle_id, source.second.pt_particle) && 
                    is_non_target_particles(ctx, destination.second.particle_id, destination.second.pt_particle)){
                        jump_noTarget_particle = true;
                }
                else {std::cout<<"ISSUE: what is this case"<<std::endl;}
            }
        }

        if (is_particle_cut) n_is_particle_cut++;
        else if (jump_target_particle ) n_jump_target_particle ++;
        else if (jump_noTarget_particle ) n_jump_noTarget_particle++;
        else if (is_electron) n_is_electron++;

       

        if(is_ghost_CutParticle) {n_is_ghost_CutParticle++;}
        else if (is_ghost_target ) {n_is_ghost_target++;}
        else if (is_ghost_Notarget ) {n_is_ghost_Notarget++;}
        else if (ghost_electron) {n_ghost_electron++;}
    }
    */
    int nT = 0;
    int nTpass = 0;
    for (boost::tie(e, eend) = edges(G); e != eend; ++e) {
        /*
        if (G[*e].solution != 1 ) continue;
        if (G[*e].mask == 0 ) continue;

        if (!(G[*e].pt > 6 && G[*e].pt < 7)) continue;
        nT++;
        if (G[*e].prediction > 0.5) {
            nTpass++;
            continue;
        }
        auto hitInfoSource = makeRange(inputHits.equal_range(G[boost::source(*e,G)].hit_id));

        std::cout<<G[*e].solution<<" "<<G[*e].prediction<<" "<<G[*e].pt<<" "<<G[boost::source(*e,G)].hit_id<<" "<<G[boost::source(*e,G)].eta<<" "<<G[boost::source(*e,G)].r<<" "<<G[boost::source(*e,G)].z<<" ";
        
        for(auto source: hitInfoSource) std::cout<<source.second.particle_id<<" ";
        std::cout<<std::endl;

        th2d_r_z_dropBin->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
       */
        
        auto hitInfoSource = makeRange(inputHits.equal_range(G[boost::source(*e,G)].hit_id));
        auto hitInfoDestination = makeRange(inputHits.equal_range(G[boost::target(*e,G)].hit_id));

        bool PUorHS_source = false;
        bool PUorHS_destination = false;

        for(auto source: hitInfoSource){
            for (auto destination: hitInfoDestination){
                if (source.second.subevent !=0 ) PUorHS_source = true;
                if (destination.second.subevent !=0 ) PUorHS_destination = true;
            }
        }

        if (!(PUorHS_source && PUorHS_destination)) continue;
        
        if (G[*e].solution == 1 && G[*e].mask==1){
            th1d_solution_score[ctx.eventNumber].Fill(G[*e].prediction);
            th1d_TPR[ctx.eventNumber].Fill(G[*e].prediction);
            th1d_pt_solution[ctx.eventNumber].Fill(G[*e].pt);

            if ( std::abs(G[boost::source(*e,G)].eta) <2 ){
                th1d_pt_solutionEtaInf2[ctx.eventNumber].Fill(G[*e].pt);
            }else{
                th1d_pt_solutionEtaSup2[ctx.eventNumber].Fill(G[*e].pt);
            }
            th1d_r_solution[ctx.eventNumber].Fill(G[boost::source(*e,G)].r);
            th1d_eta_solution[ctx.eventNumber].Fill(G[boost::source(*e,G)].eta);
            th1d_phi_solution[ctx.eventNumber].Fill(G[boost::source(*e,G)].phi);
            th2d_r_vs_z_solution[ctx.eventNumber].Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
            th2d_phi_vs_z_solution[ctx.eventNumber].Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].phi);
            th2d_pt_vs_eta_solution[ctx.eventNumber].Fill(G[boost::source(*e,G)].eta, G[*e].pt);
        }
        if (G[*e].prediction > 0.5){
            if ( G[*e].mask==1 && G[*e].solution == 1 ){
                if ( std::abs(G[boost::source(*e,G)].eta) <2 ){
                    th1d_pt_predictedEtaInf2[ctx.eventNumber].Fill(G[*e].pt);
                }else{
                    th1d_pt_predictedEtaSup2[ctx.eventNumber].Fill(G[*e].pt);
                }

                th1d_pt_predicted[ctx.eventNumber].Fill(G[*e].pt);
                th1d_r_predicted[ctx.eventNumber].Fill(G[boost::source(*e,G)].r);
                th1d_eta_predicted[ctx.eventNumber].Fill(G[boost::source(*e,G)].eta);
                th1d_phi_predicted[ctx.eventNumber].Fill(G[boost::source(*e,G)].phi);
                th2d_r_vs_z_predicted[ctx.eventNumber].Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
                th2d_phi_vs_z_predicted[ctx.eventNumber].Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].phi);
                th2d_pt_vs_eta_predicted[ctx.eventNumber].Fill(G[boost::source(*e,G)].eta, G[*e].pt);
            
            }
            if (G[*e].mask==1 && G[*e].solution == 0) {// false positive
                th2d_r_vs_z_predictedFP[ctx.eventNumber].Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
                th2d_phi_vs_z_predictedFP[ctx.eventNumber].Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].phi);
                th1d_r_predictedFP[ctx.eventNumber].Fill(G[boost::source(*e,G)].r);
                th1d_eta_predictedFP[ctx.eventNumber].Fill(G[boost::source(*e,G)].eta);
                th1d_phi_predictedFP[ctx.eventNumber].Fill(G[boost::source(*e,G)].phi);
            }
        }
        if( G[*e].mask==0){
            th1d_masked_score[ctx.eventNumber].Fill(G[*e].prediction);
        }
        if (G[*e].solution == 0 && G[*e].mask==1) {
            th1d_fake_score[ctx.eventNumber].Fill(G[*e].prediction);
            th1d_FPR[ctx.eventNumber].Fill(G[*e].prediction);
        }
        
    }
    
    std::cout<<"#### eff = "<<float(nTpass)/nT<<std::endl;

    /*
    std::cout<<"SUMMARY"<<std::endl;
    std::cout<<"# fake edges "<<n_fake<<std::endl;
    std::cout<<"          # jump target "<<n_jump_target_particle<<std::endl;
    std::cout<<"          # jump no-target "<<n_jump_noTarget_particle<<std::endl;
    std::cout<<"          # cut particle "<<n_is_particle_cut<<std::endl;
    std::cout<<"          # electrons "<<n_is_electron<<std::endl;
    std::cout<<"          # ghost "<<n_is_edge_ghost<<std::endl;
    std::cout<<"            # ghost target "<<n_is_ghost_target<<std::endl;
    std::cout<<"            # ghost no-target "<<n_is_ghost_Notarget<<std::endl;
    std::cout<<"            # ghost electrons "<<n_ghost_electron<<std::endl;
    std::cout<<"            # ghost cut particle "<<n_is_ghost_CutParticle<<std::endl;


    std::vector<int> result{n_fake, n_jump_target_particle,n_is_electron, n_jump_noTarget_particle,n_is_particle_cut, n_is_edge_ghost, n_is_ghost_target, n_is_ghost_Notarget,n_ghost_electron,n_is_ghost_CutParticle};
    m_results_threading[ctx.eventNumber] = result;
    */
    return ProcessCode::SUCCESS;
}


ProcessCode PerEdgePerformances::endRun() 
{
    
    auto path_RootFile = joinPaths(m_cfg.outputDir,"/perEdgePerformance_PU.root");// "MMefficiency_on1000to2000.root");
    TFile* rootFile_perf = TFile::Open(path_RootFile.c_str(), "RECREATE");
    rootFile_perf->cd();
    //th2d_r_z_dropBin->Write();
    
    for(int i=0; i<n_event; i++) {
        th1d_pt_predicted[i].Write();
        th1d_eta_predicted[i].Write();
        th1d_r_predicted[i].Write();
        th1d_phi_predicted[i].Write();
        th1d_eta_predictedFP[i].Write();
        th1d_r_predictedFP[i].Write();
        th1d_phi_predictedFP[i].Write();
        th1d_pt_solution[i].Write();
        th1d_eta_solution[i].Write();
        th1d_r_solution[i].Write();
        th1d_phi_solution[i].Write();

        th1d_pt_predictedEtaSup2[i].Write();
        th1d_pt_predictedEtaInf2[i].Write();
        th1d_pt_solutionEtaInf2[i].Write();
        th1d_pt_solutionEtaSup2[i].Write();

        th1d_masked_score[i].Write();
        th1d_fake_score[i].Write();
        th1d_solution_score[i].Write();
        th1d_FPR[i].Write();
        th1d_TPR[i].Write();
        

        th2d_r_vs_z_solution[i].Write();
        th2d_phi_vs_z_solution[i].Write();
        th2d_pt_vs_eta_solution[i].Write();
        th2d_r_vs_z_predicted[i].Write();
        th2d_phi_vs_z_predicted[i].Write();
        th2d_pt_vs_eta_predicted[i].Write();
        th2d_r_vs_z_predictedFP[i].Write();
        th2d_phi_vs_z_predictedFP[i].Write();
    }
    
    rootFile_perf->Close();
    
    int tot_n_fake = 0;
    int tot_n_jump_target_particle = 0;
    int tot_n_jump_noTarget_particle = 0;
    int tot_n_is_particle_cut = 0;
    int tot_n_is_electron = 0;
    int tot_n_is_edge_ghost = 0;
    int tot_n_is_ghost_target = 0;
    int tot_n_is_ghost_Notarget = 0;
    int tot_n_ghost_electron = 0;
    int tot_n_ghost_cutParticle = 0;
    int tot = 0;
    for(auto& i :m_results_threading){
        if (i.second.size()==0)continue;
        tot++;
        tot_n_fake += i.second[0];
        tot_n_jump_target_particle+= i.second[1];
        tot_n_is_electron+= i.second[2];
        tot_n_jump_noTarget_particle+= i.second[3];
        tot_n_is_particle_cut+= i.second[4];
        tot_n_is_edge_ghost+= i.second[5];
        tot_n_is_ghost_target+= i.second[6];
        tot_n_is_ghost_Notarget+= i.second[7];
        tot_n_ghost_electron+= i.second[8];
        tot_n_ghost_cutParticle+= i.second[9];
    }
    
    std::fstream summary;
    summary.open(m_cfg.outputDir +"/summary.txt", std::ios::out);

    summary<<"tot_n_fake " << tot_n_fake <<"\n" 
        <<"tot_n_jump_target_particle "<<  tot_n_jump_target_particle <<"\n" 
        <<"tot_n_is_electron "<<  tot_n_is_electron <<"\n" 
        <<"tot_n_jump_noTarget_particle "<<  tot_n_jump_noTarget_particle <<"\n" 
        <<"tot_n_is_particle_cut "<<  tot_n_is_particle_cut <<"\n" 
        <<"tot_n_is_edge_ghost "<<  tot_n_is_edge_ghost <<"\n" 
        <<"tot_n_is_ghost_target "<<  tot_n_is_ghost_target <<"\n" 
        <<"tot_n_is_ghost_Notarget "<<  tot_n_is_ghost_Notarget <<"\n" 
        <<"tot_n_ghost_electron "<<  tot_n_ghost_electron <<"\n" 
        <<"tot_n_ghost_cutParticle "<<  tot_n_ghost_cutParticle <<"\n" 
        <<std::endl;
    summary.close();
    
    return ProcessCode::SUCCESS;
}



