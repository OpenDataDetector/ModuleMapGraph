// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/graphEfficiency.hpp"
#include "ActsExamples/Io/GraphCreator/EdgeFeatureUtil.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/EventData/Index.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/Utilities/Range.hpp"
#include "ActsExamples/EventData/SimParticle.hpp"
#include <Acts/Geometry/TrackingVolume.hpp>
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "Acts/Utilities/Logger.hpp"
#include <boost/bimap.hpp>
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <limits>
#include "ActsExamples/Io/GraphCreator/EdgeFeatureUtil.hpp"

using namespace ActsExamples;

graphEfficiency::graphEfficiency(
    const graphEfficiency::Config& cfg, Acts::Logging::Level lvl)
    : m_cfg(cfg),
    m_logger(Acts::getDefaultLogger("graphEfficiency", lvl))
{
    
}


std::string graphEfficiency::name() const {
    return "graphEfficiency";
}


ProcessCode graphEfficiency::write(const AlgorithmContext& ctx) {

    //Get graph container in event store
    using PredictedGraphsContainer = std::multimap<int,ActsExamples::GraphsReader::Graph>;
    const auto& PredictedGraphs =ctx.eventStore.get<PredictedGraphsContainer>("predictedGraphs");
    //Get hits container in event store
    using HitsContainer = std::multimap<int long,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>;
    const auto& inputHits =ctx.eventStore.get<HitsContainer>("hits_PID");
    using PIDsContainer = std::multimap<int long,float>;
    const auto& inputParticles =ctx.eventStore.get<PIDsContainer>("PIDpt");
    using PIDsBarContainer = std::multimap<int long,int long>;
    const auto& inputParticleBarcode =ctx.eventStore.get<PIDsBarContainer>("PIDbarcode");
    using PIDspdgIdContainer = std::multimap<int long,int>;
    const auto& inputParticlepdg =ctx.eventStore.get<PIDspdgIdContainer>("PIDpdg");
    using Graph = ActsExamples::GraphsReader::Graph;
    Graph G;
    for (PredictedGraphsContainer::const_iterator it= PredictedGraphs.begin(); it != PredictedGraphs.end(); ++it) {
        G=it->second;
    } 

    m_numberEvent.push_back(ctx.eventNumber);

    //=================================
    // Create the histograms
    //=================================
    //histo are created in the event loop for safe thread safety: 
    //there is without a doubt a cleaner way to do that, that I don't know

    // edge level
    TH1D th1d_edges_pt_expected[126]; 
    TH1D th1d_edges_eta_expected[126]; 
    TH1D th1d_edges_r_expected[126]; 
    TH1D th1d_edges_phi_expected[126]; 
    TH2D th2d_edges_zr_expected[126]; 

    TH1D th1d_edges_pt_found[126]; 
    TH1D th1d_edges_eta_found[126]; 
    TH1D th1d_edges_r_found[126]; 
    TH1D th1d_edges_phi_found[126]; 
    TH2D th2d_edges_zr_found[126]; 

    // particles level
    TH1D th1d_particles_pt_expected[126]; 
    TH1D th1d_particles_eta_expected[126]; 
    TH1D th1d_particles_r_expected[126]; 
    TH1D th1d_particles_phi_expected[126]; 
    TH2D th2d_particles_zr_expected[126]; 

    TH1D th1d_particles_pt_found[126]; 
    TH1D th1d_particles_eta_found[126]; 
    TH1D th1d_particles_r_found[126]; 
    TH1D th1d_particles_phi_found[126]; 
    TH2D th2d_particles_zr_found[126]; 

    // distribution missing edges
    TH1D th1d_edges_pt_missing[126]; 
    TH1D th1d_edges_eta_missing[126]; 
    TH1D th1d_edges_r_missing[126]; 
    TH1D th1d_edges_phi_missing[126]; 
    TH2D th2d_edges_zr_missing[126]; 



    for(int i=0; i<126; i++) {
        std::ostringstream oss;
        oss << i;
        TString second(oss.str());
        //edges
        TString string_th1d_edges_pt_expected = "th1d_edges_pt_expected_" + std::to_string(ctx.eventNumber) +"_"+ second;
        TString string_th1d_edges_eta_expected = "th1d_edges_eta_expected_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_edges_r_expected = "th1d_edges_r_expected_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_edges_phi_expected = "th1d_edges_phi_expected_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th2d_edges_zr_expected = "th2d_edges_zr_expected_" +std::to_string(ctx.eventNumber) +"_"+ second;

        TString string_th1d_edges_pt_found = "th1d_edges_pt_found_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_edges_eta_found = "th1d_edges_eta_found_" +std::to_string(ctx.eventNumber) +"_"+ second;
        TString string_th1d_edges_r_found = "th1d_edges_r_found_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_edges_phi_found = "th1d_edges_phi_found_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th2d_edges_zr_found = "th2d_edges_zr_found_" + std::to_string(ctx.eventNumber) +"_"+second;
        

        th1d_edges_pt_expected[i]=TH1D(string_th1d_edges_pt_expected,  " ",18,ptBin);
        th1d_edges_eta_expected[i]=TH1D(string_th1d_edges_eta_expected,  " ",50, -5, 5);
        th1d_edges_r_expected[i]=TH1D(string_th1d_edges_r_expected,  " ",140,0, 1400);
        th1d_edges_phi_expected[i]=TH1D(string_th1d_edges_phi_expected,  " ",40,-4, 4);
        th2d_edges_zr_expected[i]=TH2D(string_th2d_edges_zr_expected,  " ",300,-3000,3000,140,0,1400);

        th1d_edges_pt_found[i]=TH1D(string_th1d_edges_pt_found,  " ",18,ptBin);
        th1d_edges_eta_found[i]=TH1D(string_th1d_edges_eta_found,  " ",50, -5, 5);
        th1d_edges_r_found[i]=TH1D(string_th1d_edges_r_found,  " ",140,0, 1400);
        th1d_edges_phi_found[i]=TH1D(string_th1d_edges_phi_found,  " ",40,-4, 4);
        th2d_edges_zr_found[i]=TH2D(string_th2d_edges_zr_found,  " ",300,-3000,3000,140,0,1400);

        //particles
        TString string_th1d_particles_pt_expected = "th1d_particles_pt_expected_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_particles_eta_expected = "th1d_particles_eta_expected_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_particles_r_expected = "th1d_particles_r_expected_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_particles_phi_expected = "th1d_particles_phi_expected_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th2d_particles_zr_expected = "th2d_particles_zr_expected_" + std::to_string(ctx.eventNumber) +"_"+second;

        TString string_th1d_particles_pt_found = "th1d_particles_pt_found_" +std::to_string(ctx.eventNumber) +"_"+ second;
        TString string_th1d_particles_eta_found = "th1d_particles_eta_found_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_particles_r_found = "th1d_particles_r_found_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_particles_phi_found = "th1d_particles_phi_found_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th2d_particles_zr_found = "th2d_particles_zr_found_" + std::to_string(ctx.eventNumber) +"_"+second;

        th1d_particles_pt_expected[i]=TH1D(string_th1d_particles_pt_expected,  " ",18,ptBin);
        th1d_particles_eta_expected[i]=TH1D(string_th1d_particles_eta_expected,  " ",50, -5, 5);
        th1d_particles_r_expected[i]=TH1D(string_th1d_particles_r_expected,  " ",30, 0, 300);
        th1d_particles_phi_expected[i]=TH1D(string_th1d_particles_phi_expected,  " ",40,-4, 4);
        th2d_particles_zr_expected[i]=TH2D(string_th2d_particles_zr_expected,  " ",50,-500,500,30,0,300);

        th1d_particles_pt_found[i]=TH1D(string_th1d_particles_pt_found,  " ",18,ptBin);
        th1d_particles_eta_found[i]=TH1D(string_th1d_particles_eta_found,  " ",50, -5, 5);
        th1d_particles_r_found[i]=TH1D(string_th1d_particles_r_found,  " ",140,0, 1400);
        th1d_particles_phi_found[i]=TH1D(string_th1d_particles_phi_found,  " ",40,-4, 4);
        th2d_particles_zr_found[i]=TH2D(string_th2d_particles_zr_found,  " ",50,-500,500,140,0,1400);


        //missing edges
        TString string_th1d_edges_pt_missing = "th1d_edges_pt_missing_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_edges_eta_missing = "th1d_edges_eta_missing_" +std::to_string(ctx.eventNumber) +"_"+ second;
        TString string_th1d_edges_r_missing = "th1d_edges_r_missing_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th1d_edges_phi_missing = "th1d_edges_phi_missing_" + std::to_string(ctx.eventNumber) +"_"+second;
        TString string_th2d_edges_zr_missing = "th2d_edges_zr_missing_" + std::to_string(ctx.eventNumber) +"_"+second;

        th1d_edges_pt_missing[i]=TH1D(string_th1d_edges_pt_missing,  " ",18,ptBin);
        th1d_edges_eta_missing[i]=TH1D(string_th1d_edges_eta_missing,  " ",50, -5, 5);
        th1d_edges_r_missing[i]=TH1D(string_th1d_edges_r_missing,  " ",140,0, 1400);
        th1d_edges_phi_missing[i]=TH1D(string_th1d_edges_phi_missing,  " ",40,-4, 4);
        th2d_edges_zr_missing[i]=TH2D(string_th2d_edges_zr_missing,  " ",300,-3000,3000,140,0,1400);
        

    }

    //=================================
    // Loop over all particles
    //=================================
    
    for (auto& particle : inputParticles) {

        //keep only primaries
        auto barcode = makeRange(inputParticleBarcode.equal_range(particle.first));
        int long barcode_particle=0;
        for(auto& b: barcode) barcode_particle = b.second;
        if (barcode_particle > 200000) continue;

        // veto electron
        auto pdgId = makeRange(inputParticlepdg.equal_range(particle.first));
        int long pdgID_particle =-1;
        for(auto& id: pdgId) pdgID_particle = id.second;
        if (std::abs(pdgID_particle)==11) continue;

        //veto particles leaving only 1 SP (or no SP)
        auto list_SPs = makeRange(inputHits.equal_range(particle.first));
        if (list_SPs.size() <2) continue; 
        //turn into vector
        std::vector<ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation> vect_SPs;
        for (auto& i : list_SPs) vect_SPs.push_back(i.second);

        // veto non fiducial particles ( |eta| > 4 or r > 26 cm )
        if (std::abs(vect_SPs[0].eta_particle)>4) continue;
        if (std::sqrt(vect_SPs[0].vx*vect_SPs[0].vx + vect_SPs[0].vy*vect_SPs[0].vy) > 260) continue; // 260 mm


        //Split SP management
        //=================================
        //it happens that two SPs (or even more) belonging to the same particle are on the same module (i.e split SP)
        // in that case, as the module map connect a module to another one, one of the SP is removed (the second)        
        //sort by module id 
        std::sort( vect_SPs.begin( ), vect_SPs.end( ),
        []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
            return a.athena_moduleId < b.athena_moduleId;
        } );
        //Not a clean way to do so
        //Keep only one hit if there is a split cluster: the one further away
        std::vector<size_t> m_iterator_to_delete;
        for (size_t i=0; i< vect_SPs.size()-1 ;i++){
            if (vect_SPs[i].athena_moduleId == vect_SPs[i+1].athena_moduleId && i< vect_SPs.size() -1){
                if (std::sqrt(vect_SPs[i].x_v*vect_SPs[i].x_v+vect_SPs[i].y_v*vect_SPs[i].y_v+vect_SPs[i].z_v*vect_SPs[i].z_v) > std::sqrt(vect_SPs[i+1].x_v*vect_SPs[i+1].x_v+vect_SPs[i+1].y_v*vect_SPs[i+1].y_v+vect_SPs[i+1].z_v*vect_SPs[i+1].z_v)){
                    m_iterator_to_delete.push_back(i+1);
                }else{
                    m_iterator_to_delete.push_back(i);
                }
            }
        }
        int offset =0;
        for (auto& it: m_iterator_to_delete){
            vect_SPs.erase(vect_SPs.begin()+it-offset);
            offset++;
        }
        m_iterator_to_delete.clear();
        //=================================
        //sort hit to define edges
        std::sort( vect_SPs.begin( ), vect_SPs.end( ),
        []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
            return (std::sqrt(a.x_v*a.x_v+a.y_v*a.y_v+a.z_v*a.z_v) < std::sqrt(b.x_v*b.x_v+b.y_v*b.y_v+b.z_v*b.z_v));
        } );


        // READY TO COMPUTE EFFICIENCY
        // veto on secondaries, electrons and non fiducial is already done.

        float pt_particle = particle.second; //in GeV
        int number_SPs = vect_SPs.size();
        bool isPU = false;
        bool isHS = false;
        if (vect_SPs[0].subevent == 0) {
            isHS = true;
        }else{
            isPU=true;
        }

        if (number_SPs < 3) continue;

        bool passCuts[126] = {false};

        passCuts[0] = true;
        if (isHS){
            passCuts[1] =true;
        }else { //isPU
            passCuts[2] =true;
        }

        int condition_N_SP = 3;
        int it0 = 30;
        int it1 = 31;
        int it2 = 32;
        int it3 = 33;
        int it4 = 34;
        int it5 = 35;
        
        while(number_SPs>=condition_N_SP || condition_N_SP!=13){

            if (pt_particle>=1.){
                passCuts[it3] = true;
                if (isHS) passCuts[it4] = true;
                else passCuts[it5] = true;
            }else{
                passCuts[it0] = true;
                if (isHS) passCuts[it1] = true;
                else passCuts[it2] = true;
            }

            it0 += 10;
            it1 += 10;
            it2 += 10;
            it3 += 10;
            it4 += 10;
            it5 += 10;
            condition_N_SP++;
        }
        
        float R_vextex = R(vect_SPs[0].vx, vect_SPs[0].vy);
        float eta_particle = vect_SPs[0].eta_particle;
        //particles

        for(auto & levelCut: levelCuts) {
            if (passCuts[levelCut]){
                th1d_particles_pt_expected[levelCut].Fill(pt_particle);
                th1d_particles_eta_expected[levelCut].Fill(eta_particle);
                th1d_particles_r_expected[levelCut].Fill(R_vextex);
                th2d_particles_zr_expected[levelCut].Fill(vect_SPs[0].vz, R_vextex);
            }
        }

        
        Graph::vertex_iterator v, vend; //vertex iterator
        boost::graph_traits<Graph>::vertex_descriptor v1,v2;
        int n_true_edge = 0;

        
        //look for the existence of edges between successive SP
        for (size_t h=0; h<vect_SPs.size()-1; h++){
           
            float eta = Eta(vect_SPs[h].x, vect_SPs[h].y, vect_SPs[h].z);
            float phi = Phi(vect_SPs[h].x, vect_SPs[h].y);
            float r = R(vect_SPs[h].x, vect_SPs[h].y);

            int hit1 = vect_SPs[h].hit_id;
            int hit2 = vect_SPs[h+1].hit_id;

            for(auto & levelCut: levelCuts) {
                if (passCuts[levelCut]){
                    th1d_edges_pt_expected[levelCut].Fill(particle.second);
                    th1d_edges_eta_expected[levelCut].Fill(eta);
                    th1d_edges_r_expected[levelCut].Fill(r);
                    th1d_edges_phi_expected[levelCut].Fill(phi);
                    th2d_edges_zr_expected[levelCut].Fill(vect_SPs[h].z, r);
                }
            }

            v1 = -1;
            v2 = -1;
            for (boost::tie(v, vend) = vertices(G); v != vend; ++v) {
                if (G[*v].hit_id == hit1) v1 = *v;
                if (G[*v].hit_id == hit2) v2 = *v;
            }
            if (v1==-1 || v2==-1) continue;
            bool condition=false;
            if (m_cfg.isModuleMap) condition = (boost::edge(v1, v2, G).second);
            else if (m_cfg.isMetricLearning) condition = (boost::edge(v1, v2, G).second || boost::edge(v2, v1, G).second) ;

            if (condition){
                n_true_edge++;
                for(auto & levelCut: levelCuts) {
                    if (passCuts[levelCut]){
                        th1d_edges_pt_found[levelCut].Fill(particle.second);
                        th1d_edges_eta_found[levelCut].Fill(eta);
                        th1d_edges_r_found[levelCut].Fill(r);
                        th1d_edges_phi_found[levelCut].Fill(phi);
                        th2d_edges_zr_found[levelCut].Fill(vect_SPs[h].z, r);
                    }
                }
            }else{
                for(auto & levelCut: levelCuts) {
                    if (passCuts[levelCut]){
                        th1d_edges_pt_missing[levelCut].Fill(particle.second);
                        th1d_edges_eta_missing[levelCut].Fill(eta);
                        th1d_edges_r_missing[levelCut].Fill(r);
                        th1d_edges_phi_missing[levelCut].Fill(phi);
                        th2d_edges_zr_missing[levelCut].Fill(vect_SPs[h].z, r);
                    }
                }
            }

        }

        if (n_true_edge == number_SPs-1){
            for(auto & levelCut: levelCuts) {
                if (passCuts[levelCut]){
                    th1d_particles_pt_found[levelCut].Fill(particle.second);
                    th1d_particles_eta_found[levelCut].Fill(vect_SPs[0].eta_particle);
                    th1d_particles_r_found[levelCut].Fill(R_vextex);
                    th2d_particles_zr_found[levelCut].Fill(vect_SPs[0].vz, R_vextex);
                }
            }
        }
    }

    std::string method;
    if (m_cfg.isModuleMap) method = "_MM";    
    if (m_cfg.isMetricLearning) method = "_ML";

    TString path_RootFile = m_cfg.outputDir + "/graphConstructionEfficiency_" + std::to_string(ctx.eventNumber) +method+ ".root";
    TFile* rootFile_perf = TFile::Open(path_RootFile, "RECREATE");
    rootFile_perf->cd();

    for(auto & levelCut: levelCuts) {

        // edges
        th1d_edges_pt_expected[levelCut].Write();
        th1d_edges_eta_expected[levelCut].Write();
        th1d_edges_r_expected[levelCut].Write();
        th1d_edges_phi_expected[levelCut].Write();
        th2d_edges_zr_expected[levelCut].Write();

        th1d_edges_pt_found[levelCut].Write();
        th1d_edges_eta_found[levelCut].Write();
        th1d_edges_r_found[levelCut].Write();
        th1d_edges_phi_found[levelCut].Write();
        th2d_edges_zr_found[levelCut].Write();

        // particles
        th1d_particles_pt_expected[levelCut].Write();
        th1d_particles_eta_expected[levelCut].Write();
        th1d_particles_r_expected[levelCut].Write();
        th1d_particles_phi_expected[levelCut].Write();
        th2d_particles_zr_expected[levelCut].Write();

        th1d_particles_pt_found[levelCut].Write();
        th1d_particles_eta_found[levelCut].Write();
        th1d_particles_r_found[levelCut].Write();
        th1d_particles_phi_found[levelCut].Write();
        th2d_particles_zr_found[levelCut].Write();

        //missing edges
        th1d_edges_pt_missing[levelCut].Write();
        th1d_edges_eta_missing[levelCut].Write();
        th1d_edges_r_missing[levelCut].Write();
        th1d_edges_phi_missing[levelCut].Write();
        th2d_edges_zr_missing[levelCut].Write();
    }
    rootFile_perf->Close();
    

    return ProcessCode::SUCCESS;
}


ProcessCode graphEfficiency::endRun()
{
 

    sort(m_numberEvent.begin(), m_numberEvent.end());

    int max_eventID = m_numberEvent[m_numberEvent.size() - 1];
    int min_eventID = m_numberEvent[0];

    std::string method;
    if (m_cfg.isModuleMap) method = "_MM";
    if (m_cfg.isMetricLearning) method = "_ML";

    // edge level
    TH1D th1d_edges_pt_expectedSum[126]; 
    TH1D th1d_edges_eta_expectedSum[126]; 
    TH1D th1d_edges_r_expectedSum[126]; 
    TH1D th1d_edges_phi_expectedSum[126]; 
    TH2D th2d_edges_zr_expectedSum[126]; 

    TH1D th1d_edges_pt_foundSum[126]; 
    TH1D th1d_edges_eta_foundSum[126]; 
    TH1D th1d_edges_r_foundSum[126]; 
    TH1D th1d_edges_phi_foundSum[126]; 
    TH2D th2d_edges_zr_foundSum[126]; 

    // particles level
    TH1D th1d_particles_pt_expectedSum[126]; 
    TH1D th1d_particles_eta_expectedSum[126]; 
    TH1D th1d_particles_r_expectedSum[126]; 
    TH1D th1d_particles_phi_expectedSum[126]; 
    TH2D th2d_particles_zr_expectedSum[126]; 

    TH1D th1d_particles_pt_foundSum[126]; 
    TH1D th1d_particles_eta_foundSum[126]; 
    TH1D th1d_particles_r_foundSum[126]; 
    TH1D th1d_particles_phi_foundSum[126]; 
    TH2D th2d_particles_zr_foundSum[126]; 

    //missing edges
    TH1D th1d_edges_pt_missingSum[126]; 
    TH1D th1d_edges_eta_missingSum[126]; 
    TH1D th1d_edges_r_missingSum[126]; 
    TH1D th1d_edges_phi_missingSum[126]; 
    TH2D th2d_edges_zr_missingSum[126]; 


    for(int i=0; i<126; i++) {
        std::ostringstream oss;
        oss << i;
        TString second(oss.str());
        //edges
        TString string_th1d_edges_pt_expectedSum = "th1d_edges_pt_expectedSum_" + second;
        TString string_th1d_edges_eta_expectedSum = "th1d_edges_eta_expectedSum_" + second;
        TString string_th1d_edges_r_expectedSum = "th1d_edges_r_expectedSum_" + second;
        TString string_th1d_edges_phi_expectedSum = "th1d_edges_phi_expectedSum_" + second;
        TString string_th2d_edges_zr_expectedSum = "th2d_edges_zr_expectedSum_" + second;

        TString string_th1d_edges_pt_foundSum = "th1d_edges_pt_foundSum_" + second;
        TString string_th1d_edges_eta_foundSum = "th1d_edges_eta_foundSum_" + second;
        TString string_th1d_edges_r_foundSum = "th1d_edges_r_foundSum_" + second;
        TString string_th1d_edges_phi_foundSum = "th1d_edges_phi_foundSum_" + second;
        TString string_th2d_edges_zr_foundSum = "th2d_edges_zr_foundSum_" + second;

        th1d_edges_pt_expectedSum[i]=TH1D(string_th1d_edges_pt_expectedSum,  " ",18,ptBin);
        th1d_edges_eta_expectedSum[i]=TH1D(string_th1d_edges_eta_expectedSum,  " ",50, -5, 5);
        th1d_edges_r_expectedSum[i]=TH1D(string_th1d_edges_r_expectedSum,  " ",140,0, 1400);
        th1d_edges_phi_expectedSum[i]=TH1D(string_th1d_edges_phi_expectedSum,  " ",40,-4, 4);
        th2d_edges_zr_expectedSum[i]=TH2D(string_th2d_edges_zr_expectedSum,  " ",300,-3000,3000,140,0,1400);

        th1d_edges_pt_foundSum[i]=TH1D(string_th1d_edges_pt_foundSum,  " ",18,ptBin);
        th1d_edges_eta_foundSum[i]=TH1D(string_th1d_edges_eta_foundSum,  " ",50, -5, 5);
        th1d_edges_r_foundSum[i]=TH1D(string_th1d_edges_r_foundSum,  " ",140,0, 1400);
        th1d_edges_phi_foundSum[i]=TH1D(string_th1d_edges_phi_foundSum,  " ",40,-4, 4);
        th2d_edges_zr_foundSum[i]=TH2D(string_th2d_edges_zr_foundSum,  " ",300,-3000,3000,140,0,1400);

        //particles
        TString string_th1d_particles_pt_expectedSum = "th1d_particles_pt_expectedSum_" + second;
        TString string_th1d_particles_eta_expectedSum = "th1d_particles_eta_expectedSum_" + second;
        TString string_th1d_particles_r_expectedSum = "th1d_particles_r_expectedSum_" + second;
        TString string_th1d_particles_phi_expectedSum = "th1d_particles_phi_expectedSum_" + second;
        TString string_th2d_particles_zr_expectedSum = "th2d_particles_zr_expectedSum_" + second;

        TString string_th1d_particles_pt_foundSum = "th1d_particles_pt_foundSum_" + second;
        TString string_th1d_particles_eta_foundSum = "th1d_particles_eta_foundSum_" + second;
        TString string_th1d_particles_r_foundSum = "th1d_particles_r_foundSum_" + second;
        TString string_th1d_particles_phi_foundSum = "th1d_particles_phi_foundSum_" + second;
        TString string_th2d_particles_zr_foundSum = "th2d_particles_zr_foundSum_" + second;

        th1d_particles_pt_expectedSum[i]=TH1D(string_th1d_particles_pt_expectedSum,  " ",18,ptBin);
        th1d_particles_eta_expectedSum[i]=TH1D(string_th1d_particles_eta_expectedSum,  " ",50, -5, 5);
        th1d_particles_r_expectedSum[i]=TH1D(string_th1d_particles_r_expectedSum,  " ",30,0, 300);
        th1d_particles_phi_expectedSum[i]=TH1D(string_th1d_particles_phi_expectedSum,  " ",40,-4, 4);
        th2d_particles_zr_expectedSum[i]=TH2D(string_th2d_particles_zr_expectedSum,  " ",50,-500,500,30,0,300);

        th1d_particles_pt_foundSum[i]=TH1D(string_th1d_particles_pt_foundSum,  " ",18,ptBin);
        th1d_particles_eta_foundSum[i]=TH1D(string_th1d_particles_eta_foundSum,  " ",50, -5, 5);
        th1d_particles_r_foundSum[i]=TH1D(string_th1d_particles_r_foundSum,  " ",140,0, 1400);
        th1d_particles_phi_foundSum[i]=TH1D(string_th1d_particles_phi_foundSum,  " ",40,-4, 4);
        th2d_particles_zr_foundSum[i]=TH2D(string_th2d_particles_zr_foundSum,  " ",50,-500,500,140,0,1400);

        // missing edges
        TString string_th1d_edges_pt_missingSum = "th1d_edges_pt_missingSum_" + second;
        TString string_th1d_edges_eta_missingSum = "th1d_edges_eta_missingSum_" + second;
        TString string_th1d_edges_r_missingSum = "th1d_edges_r_missingSum_" + second;
        TString string_th1d_edges_phi_missingSum = "th1d_edges_phi_missingSum_" + second;
        TString string_th2d_edges_zr_missingSum = "th2d_edges_zr_missingSum_" + second;

        th1d_edges_pt_missingSum[i]=TH1D(string_th1d_edges_pt_missingSum,  " ",18,ptBin);
        th1d_edges_eta_missingSum[i]=TH1D(string_th1d_edges_eta_missingSum,  " ",50, -5, 5);
        th1d_edges_r_missingSum[i]=TH1D(string_th1d_edges_r_missingSum,  " ",140,0, 1400);
        th1d_edges_phi_missingSum[i]=TH1D(string_th1d_edges_phi_missingSum,  " ",40,-4, 4);
        th2d_edges_zr_missingSum[i]=TH2D(string_th2d_edges_zr_missingSum,  " ",300,-3000,3000,140,0,1400);
    }


    std::cout<<"Compute histograms fo event range ["<<min_eventID<<" ,"<<max_eventID<<"]"<<std::endl;

    for(int i=min_eventID; i<max_eventID+1; i++){
        

        TString path_RootFile = m_cfg.outputDir + "/graphConstructionEfficiency_" + std::to_string(i) +method+".root";
        TFile* f = TFile::Open(path_RootFile, "READ");

        for(auto & levelCut: levelCuts) {

            //edges
            TH1D* th1d_edges_ptSol = (TH1D*)f->Get(("th1d_edges_pt_expected_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_edges_etaSol = (TH1D*)f->Get(("th1d_edges_eta_expected_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_edges_rSol = (TH1D*)f->Get(("th1d_edges_r_expected_" +std::to_string(i) +"_"+ std::to_string(levelCut)).c_str() );
            TH1D* th1d_edges_phiSol = (TH1D*)f->Get(("th1d_edges_phi_expected_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH2D* th2d_edges_zrSol = (TH2D*)f->Get(("th2d_edges_zr_expected_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            th1d_edges_pt_expectedSum[levelCut].Add(th1d_edges_ptSol);
            th1d_edges_eta_expectedSum[levelCut].Add(th1d_edges_etaSol);
            th1d_edges_r_expectedSum[levelCut].Add(th1d_edges_rSol);
            th1d_edges_phi_expectedSum[levelCut].Add(th1d_edges_phiSol);
            th2d_edges_zr_expectedSum[levelCut].Add(th2d_edges_zrSol);

            TH1D* th1d_edges_ptfound = (TH1D*)f->Get(("th1d_edges_pt_found_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_edges_etafound = (TH1D*)f->Get(("th1d_edges_eta_found_" +std::to_string(i) +"_"+ std::to_string(levelCut)).c_str() );
            TH1D* th1d_edges_rfound = (TH1D*)f->Get(("th1d_edges_r_found_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_edges_phifound = (TH1D*)f->Get(("th1d_edges_phi_found_" +std::to_string(i) +"_"+ std::to_string(levelCut)).c_str() );
            TH2D* th2d_edges_zrfound = (TH2D*)f->Get(("th2d_edges_zr_found_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            th1d_edges_pt_foundSum[levelCut].Add(th1d_edges_ptfound);
            th1d_edges_eta_foundSum[levelCut].Add(th1d_edges_etafound);
            th1d_edges_r_foundSum[levelCut].Add(th1d_edges_rfound);
            th1d_edges_phi_foundSum[levelCut].Add(th1d_edges_phifound);
            th2d_edges_zr_foundSum[levelCut].Add(th2d_edges_zrfound);

            //particles
            TH1D* th1d_particles_ptSol = (TH1D*)f->Get(("th1d_particles_pt_expected_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_particles_etaSol = (TH1D*)f->Get(("th1d_particles_eta_expected_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_particles_rSol = (TH1D*)f->Get(("th1d_particles_r_expected_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH2D* th2d_particles_zrSol = (TH2D*)f->Get(("th2d_particles_zr_expected_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            th1d_particles_pt_expectedSum[levelCut].Add(th1d_particles_ptSol);
            th1d_particles_eta_expectedSum[levelCut].Add(th1d_particles_etaSol);
            th1d_particles_r_expectedSum[levelCut].Add(th1d_particles_rSol);
            th2d_particles_zr_expectedSum[levelCut].Add(th2d_particles_zrSol);

            TH1D* th1d_particles_ptfound = (TH1D*)f->Get(("th1d_particles_pt_found_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_particles_etafound = (TH1D*)f->Get(("th1d_particles_eta_found_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_particles_rfound = (TH1D*)f->Get(("th1d_particles_r_found_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH2D* th2d_particles_zrfound = (TH2D*)f->Get(("th2d_particles_zr_found_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            th1d_particles_pt_foundSum[levelCut].Add(th1d_particles_ptfound);
            th1d_particles_eta_foundSum[levelCut].Add(th1d_particles_etafound);
            th1d_particles_r_foundSum[levelCut].Add(th1d_particles_rfound);
            th2d_particles_zr_foundSum[levelCut].Add(th2d_particles_zrfound);

            //missing edges
            TH1D* th1d_edges_ptmissing = (TH1D*)f->Get(("th1d_edges_pt_missing_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_edges_etamissing = (TH1D*)f->Get(("th1d_edges_eta_missing_" +std::to_string(i) +"_"+ std::to_string(levelCut)).c_str() );
            TH1D* th1d_edges_rmissing = (TH1D*)f->Get(("th1d_edges_r_missing_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            TH1D* th1d_edges_phimissing = (TH1D*)f->Get(("th1d_edges_phi_missing_" +std::to_string(i) +"_"+ std::to_string(levelCut)).c_str() );
            TH2D* th2d_edges_zrmissing = (TH2D*)f->Get(("th2d_edges_zr_missing_" + std::to_string(i) +"_"+std::to_string(levelCut)).c_str() );
            th1d_edges_pt_missingSum[levelCut].Add(th1d_edges_ptmissing);
            th1d_edges_eta_missingSum[levelCut].Add(th1d_edges_etamissing);
            th1d_edges_r_missingSum[levelCut].Add(th1d_edges_rmissing);
            th1d_edges_phi_missingSum[levelCut].Add(th1d_edges_phimissing);
            th2d_edges_zr_missingSum[levelCut].Add(th2d_edges_zrmissing);

        }
    }
    

    TString path_RootFileOut = m_cfg.outputDir + "/graphConstructionEfficiency_TOTAL"+ method +".root";
    TFile* fout = TFile::Open(path_RootFileOut, "RECREATE");

    fout->cd();

    for(auto & levelCut: levelCuts) {

        //edges
        th1d_edges_pt_expectedSum[levelCut].Write();
        th1d_edges_eta_expectedSum[levelCut].Write();
        th1d_edges_r_expectedSum[levelCut].Write();
        th1d_edges_phi_expectedSum[levelCut].Write();
        th2d_edges_zr_expectedSum[levelCut].Write();

        th1d_edges_pt_foundSum[levelCut].Write();
        th1d_edges_eta_foundSum[levelCut].Write();
        th1d_edges_r_foundSum[levelCut].Write();
        th1d_edges_phi_foundSum[levelCut].Write();
        th2d_edges_zr_foundSum[levelCut].Write();

        //particles
        th1d_particles_pt_expectedSum[levelCut].Write();
        th1d_particles_eta_expectedSum[levelCut].Write();
        th1d_particles_r_expectedSum[levelCut].Write();
        th1d_particles_phi_expectedSum[levelCut].Write();
        th2d_particles_zr_expectedSum[levelCut].Write();

        th1d_particles_pt_foundSum[levelCut].Write();
        th1d_particles_eta_foundSum[levelCut].Write();
        th1d_particles_r_foundSum[levelCut].Write();
        th1d_particles_phi_foundSum[levelCut].Write();
        th2d_particles_zr_foundSum[levelCut].Write();

        //edges missing
        th1d_edges_pt_missingSum[levelCut].Write();
        th1d_edges_eta_missingSum[levelCut].Write();
        th1d_edges_r_missingSum[levelCut].Write();
        th1d_edges_phi_missingSum[levelCut].Write();
        th2d_edges_zr_missingSum[levelCut].Write();

    }

    fout->Close();

    return ProcessCode::SUCCESS;
}



