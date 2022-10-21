// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/ClassificationCutStudy.hpp"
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

ClassificationCutStudy::ClassificationCutStudy(
    const ClassificationCutStudy::Config& cfg, Acts::Logging::Level lvl)
    : m_cfg(cfg),
    //m_world(nullptr),
    m_logger(Acts::getDefaultLogger("ClassificationCutStudy", lvl))
{
    for(int i=0; i<2000;i++){
        std::map<int,std::vector<std::vector<float>>> map_vide;
        m_thread_safe_results.push_back(map_vide);
        std::vector<std::vector<float>> vide{};
        fake_classification.push_back(vide);
        true_classification.push_back(vide);
    }

    th2d_r_z_true=new TH2D("th2d_r_z_true","th2d_r_z_true",300,-3000,3000,140,0,1400);
    th2d_r_z_fake=new TH2D("th2d_r_z_fake","th2d_r_z_fake",300,-3000,3000,140,0,1400);
    th2d_r_z_mask=new TH2D("th2d_r_z_mask","th2d_r_z_mask",300,-3000,3000,140,0,1400);
    th2d_r_z_nEntries_true=new TH2D("th2d_r_z_nEntries_true","th2d_r_z_nEntries_true",300,-3000,3000,140,0,1400);
    th2d_r_z_nEntries_fake=new TH2D("th2d_r_z_nEntries_fake","th2d_r_z_nEntries_fake",300,-3000,3000,140,0,1400);
    th2d_r_z_nEntries_mask=new TH2D("th2d_r_z_nEntries_mask","th2d_r_z_nEntries_mask",300,-3000,3000,140,0,1400);

    th2d_r_z_trueZoom=new TH2D("th2d_r_z_trueZoom","th2d_r_z_trueZoom",300,-3000,3000,140,0,1400);
    th2d_r_z_fakeZoom=new TH2D("th2d_r_z_fakeZoom","th2d_r_z_fakeZoom",300,-3000,3000,140,0,1400);
    th2d_r_z_maskZoom=new TH2D("th2d_r_z_maskZoom","th2d_r_z_maskZoom",300,-3000,3000,140,0,1400);
    th2d_r_z_nEntriesZoom_true=new TH2D("th2d_r_z_nEntriesZoom_true","th2d_r_z_nEntriesZoom_true",300,-3000,3000,140,0,1400);
    th2d_r_z_nEntriesZoom_fake=new TH2D("th2d_r_z_nEntriesZoom_fake","th2d_r_z_nEntriesZoom_fake",300,-3000,3000,140,0,1400);
    th2d_r_z_nEntriesZoom_mask=new TH2D("th2d_r_z_nEntriesZoom_mask","th2d_r_z_nEntriesZoom_mask",300,-3000,3000,140,0,1400);

    th2d_score_vs_pt_mask=new TH2D("th2d_score_vs_pt_mask","th2d_score_vs_pt_mask",200,0,200,100,0,1);
}


std::string ClassificationCutStudy::name() const {
    return "ClassificationCutStudy";
}

ProcessCode ClassificationCutStudy::write(const AlgorithmContext& ctx) {

    int n_max_region = 16;
    /*========================================
    Let's slice ITk into 7 regions:
        * 0 = all others cases which are very uncommon in principle
        * 1 = pixel EC negative
        * 2 = pixel barrel
        * 3 = pixel EC positive
        * 4 = strip EC negative
        * 5 = strip barrel
        * 6 = strip EC positive
        * 7 = pixel EC negative <=> pixel barrel
        * 8 = pixel EC positive <=> pixel barrel
        * 9 = strip EC negative <=> strip barrel
        * 10 = strip EC positive <=> strip barrel
        * 11 = pixel barrel <=> strip barrel
        * 12 = strip EC positive <=> pixel EC positive
        * 13 = strip EC negative <=> pixel EC negative
        * 14 = strip EC negative <=> pixel barrel
        * 15 = strip EC positive <=> pixel barrel

    ========================================*/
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

    Graph::edge_iterator e, eend; //edge iterator
    std::vector<std::vector<float>> solutions_split;
    std::vector<std::vector<float>> predictions_split;
    std::vector<std::vector<float>> v_fake_classification;
    std::vector<std::vector<float>> v_true_classification;

    for (int i =0; i<n_max_region; i++){
        std::vector<float> vide{};
        solutions_split.push_back(vide);
        predictions_split.push_back(vide);
        v_fake_classification.push_back(vide);
        v_true_classification.push_back(vide);
    }

    int long n_unMasked_edges = 0;
    for (boost::tie(e, eend) = edges(G); e != eend; ++e) {
       

       auto hitInfoSource = makeRange(inputHits.equal_range(G[boost::source(*e,G)].hit_id));
        auto hitInfoDestination = makeRange(inputHits.equal_range(G[boost::target(*e,G)].hit_id));
        ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation SPtarget;
        ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation SPsource;
        for (auto destination: hitInfoDestination){
            SPtarget = destination.second;
            break; //only position is of interest here, don't care if it is a shared SP
        }
        for (auto source: hitInfoSource){
            SPsource = source.second;
            break; //only position is of interest here, don't care if it is a shared SP
        } 
       int region = define_zone(SPsource, SPtarget);
    
        if (G[*e].mask == 0) {
            th2d_r_z_mask->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r, G[*e].prediction);
            th2d_r_z_nEntries_mask->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
            th2d_score_vs_pt_mask->Fill(G[*e].pt, G[*e].prediction);
            if (region == 5 && G[*e].prediction>=0.85 && G[*e].prediction<=0.95){
                th2d_r_z_maskZoom ->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r, G[*e].prediction);
                th2d_r_z_nEntriesZoom_mask->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
            }
            continue;
        }
        n_unMasked_edges++;

        solutions_split[region].push_back(G[*e].solution);
        predictions_split[region].push_back(G[*e].prediction);

        if (G[*e].solution == 1){
            v_true_classification[region].push_back(G[*e].prediction);
            th2d_r_z_true->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r, G[*e].prediction);
            th2d_r_z_nEntries_true->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
            if (region == 5 && G[*e].prediction>=0.85 && G[*e].prediction<=0.95) {
                th2d_r_z_trueZoom->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r, G[*e].prediction);
                th2d_r_z_nEntriesZoom_true->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
            }
        }
        else{
            v_fake_classification[region].push_back(G[*e].prediction);
            th2d_r_z_fake->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r, G[*e].prediction);
            th2d_r_z_nEntries_fake->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
            if (region == 5 && G[*e].prediction>=0.85 && G[*e].prediction<=0.95) {
                th2d_r_z_fakeZoom->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r, G[*e].prediction);
                th2d_r_z_nEntriesZoom_fake->Fill(G[boost::source(*e,G)].z, G[boost::source(*e,G)].r);
            }
        }
    }

    true_classification[ctx.eventNumber] = v_true_classification;
    fake_classification[ctx.eventNumber] = v_fake_classification;

    int check = 0;
    std::map<int,std::vector<std::vector<float>>> results_per_region;
    for (int region =0; region<n_max_region; region++){
        results_per_region[region] = computeMetrics_scoreDependant(solutions_split[region], predictions_split[region]);//vector {eff,pur}
        //create a map with {region,vector{eff,pur}} the size of the vector is 100, it corresponds to the cut on the edge score
        check+=solutions_split[region].size();
        std::cout<<region<<" "<<solutions_split[region].size()<<std::endl;
    }
    m_thread_safe_results[ctx.eventNumber] = results_per_region;

    std::cout<<ctx.eventNumber<<" "<<"There are "<<n_unMasked_edges-check<<" missing edges"<<std::endl;
    
    return ProcessCode::SUCCESS;
}


ProcessCode ClassificationCutStudy::endRun() 
{

    int n_max_region = 16;
    //initialize objects
    std::map<int,std::vector<std::vector<float>>> mean_results_per_region;
    for (int region =0; region<n_max_region; region++){
            std::vector<std::vector<float>> efficiency_purity_scoreDependant;
            for (int score = 0; score<101; score++){
                 std::vector<float> init{0.,0.};
                efficiency_purity_scoreDependant.push_back(init);
            }
            mean_results_per_region[region] = efficiency_purity_scoreDependant;
    }

    //compute mean over the evnt
    int n_event_seen = 0;
    for(int evnt=0; evnt<2000;evnt++){
        if (m_thread_safe_results[evnt].size()==0) continue;
        n_event_seen++;
        //for each region
        for (int region =0; region<n_max_region; region++){
            //for each score
            for (int score = 0; score<101; score++){
                mean_results_per_region[region][score][0] += m_thread_safe_results[evnt][region][score][0];  //efficiency
                mean_results_per_region[region][score][1] += m_thread_safe_results[evnt][region][score][1];  //efficiency
            }
        }
    }

    std::fstream summary;
    summary.open(m_cfg.outputDir +"/summary.txt", std::ios::out);
    //Find best score cut to applied to each region
    for (int region =0; region<n_max_region; region++){
           
            for (int score = 100; score>0; score--){
            summary<<region<<" "<<score<<" "<<mean_results_per_region[region][score][0]/n_event_seen<<" "<<mean_results_per_region[region][score][1]/n_event_seen<<std::endl;
            }


            bool not_found = true;
            float target_efficiency = 0.98;
            while (not_found){
                if (target_efficiency < 0.01) {
                    not_found=false;
                    int score = 0.01;
                    std::cout<<"Region 0 efficiency "<<region<<" : efficiency = "<<mean_results_per_region[region][score][0] / n_event_seen 
                                                <<" / purity = "<<mean_results_per_region[region][score][1] / n_event_seen
                                                <<" / score = "<<score / 100.
                                                <<std::endl; 
                    continue;
                }
                for (int score = 100; score>0; score--){
                    if ((mean_results_per_region[region][score][0] / n_event_seen)>target_efficiency){
                    std::cout<<"Region "<<region<<" : efficiency = "<<mean_results_per_region[region][score][0] / n_event_seen 
                                                <<" / purity = "<<mean_results_per_region[region][score][1] / n_event_seen
                                                <<" / score = "<<score / 100.
                                                <<std::endl; 
                    not_found = false;
                    break;
                    }
                }
                target_efficiency -= 0.005;
            }
    }
    summary.close();



    //Histograms of classification per region:
    for(int region=0; region<n_max_region; region++) {

        std::ostringstream oss;
        oss << region;
        TString second(oss.str());

        TString all_th1d_true_classification(th1d_string_true_classification);
        all_th1d_true_classification +=second;
        th1d_true_classification[region]=TH1D(all_th1d_true_classification,  " ",100,0,1);

        TString all_th1d_fake_classification(th1d_string_fake_classification);
        all_th1d_fake_classification +=second;
        th1d_fake_classification[region]=TH1D(all_th1d_fake_classification,  " ",100,0,1);
    }


    for(int evt = 0; evt<2000; evt++){
        if (true_classification[evt].size() == 0) continue;

        for(int region=0; region<n_max_region; region++) {
            for(auto &score: true_classification[evt][region]) th1d_true_classification[region].Fill(score);
            for(auto &score: fake_classification[evt][region]) th1d_fake_classification[region].Fill(score);
        }
    }

    auto path_RootFile = joinPaths(m_cfg.outputDir,"/CutStudy.root");// "MMefficiency_on1000to2000.root");
    TFile* rootFile_perf = TFile::Open(path_RootFile.c_str(), "RECREATE");
    rootFile_perf->cd();
    for(int region=0; region<n_max_region; region++) {
        th1d_fake_classification[region].Write();
        th1d_true_classification[region].Write();
    }
    th2d_r_z_fake ->Write();
    th2d_r_z_true ->Write();
    th2d_r_z_mask ->Write();
    th2d_r_z_nEntries_true->Write();
    th2d_r_z_nEntries_fake->Write();
    th2d_r_z_nEntries_mask->Write();
    th2d_score_vs_pt_mask->Write();

    th2d_r_z_trueZoom->Write();
    th2d_r_z_fakeZoom->Write();
    th2d_r_z_maskZoom->Write();
    th2d_r_z_nEntriesZoom_true->Write();
    th2d_r_z_nEntriesZoom_fake->Write();
    th2d_r_z_nEntriesZoom_mask->Write();

    rootFile_perf->Close();
    
    return ProcessCode::SUCCESS;
}



