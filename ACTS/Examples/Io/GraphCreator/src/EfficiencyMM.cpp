// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.


#include "ActsExamples/Io/GraphCreator/EfficiencyMM.hpp"
#include "ActsExamples/Io/GraphCreator/EdgeFeatureUtil.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv_graphCreation.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include "Acts/Utilities/Logger.hpp"

using namespace ActsExamples;


EfficiencyMM::EfficiencyMM(
				       const EfficiencyMM::Config& cfg, Acts::Logging::Level lvl)
  : m_cfg(cfg),
    m_logger(Acts::getDefaultLogger("EfficiencyMM", lvl))

{
  std::cout<<"#############"<<"\n"
           <<"Input options: "<<"\n"
           <<"  #module map = "<<m_cfg.inputModuleMap<<"\n"
           <<std::endl;
           
  if ( m_cfg.inputModuleMap.empty() ) {
    throw std::invalid_argument("Missing Module Map");
  }
  
  // Retrieve the module map from file
  // ---------------------------------
  m_mmFile = TFile::Open(m_cfg.inputModuleMap.c_str(),"READ");

  if( !m_mmFile ){
    throw std::invalid_argument("Cannot open file "+m_cfg.inputModuleMap);
  }

  m_modMap = nullptr;
  m_modMap = (ModuleMap*) m_mmFile->Get("ModuleMap");

  if( !m_modMap ){
    throw std::runtime_error("Cannot retrieve ModuleMap from "+m_cfg.inputModuleMap);
  }

  ACTS_INFO("Number of module connections in module map: "<<m_modMap->Map().size());

  // Initialize counters
  // -------------------
  m_n_edges_true = 0;
  m_n_edges_inMM = 0;
  m_n_edges_notInMM = 0;
  m_n_edges_pass = 0;
  m_n_edges_fail = 0;


  // Histograms
  // ----------
  th1d_pt=new TH1D("th1d_pt","th1d_pt",100,0,200);
  th1d_eta=new TH1D("th1d_eta","th1d_eta",50,-5,5);
  th1d_phi=new TH1D("th1d_phi","th1d_phi",40,-4,4);

  th1d_pt_pass=new TH1D("th1d_pt_pass","th1d_pt_pass",100,0,200);
  th1d_eta_pass=new TH1D("th1d_eta_pass","th1d_eta_pass",50,-5,5);
  th1d_phi_pass=new TH1D("th1d_phi_pass","th1d_phi_pass",40,-4,4);

  th1d_pt_connection=new TH1D("th1d_pt_connection","th1d_pt_connection",100,0,200);
  th1d_eta_connection=new TH1D("th1d_eta_connection","th1d_eta_connection",50,-5,5);
  th1d_phi_connection=new TH1D("th1d_phi_connection","th1d_phi_connection",40,-4,4);

  m_hists.push_back(th1d_pt);
  m_hists.push_back(th1d_eta);
  m_hists.push_back(th1d_phi);

  m_hists.push_back(th1d_pt_pass);
  m_hists.push_back(th1d_eta_pass);
  m_hists.push_back(th1d_phi_pass);

  m_hists.push_back(th1d_pt_connection);
  m_hists.push_back(th1d_eta_connection);
  m_hists.push_back(th1d_phi_connection);

}

EfficiencyMM::~EfficiencyMM(){
  m_mmFile->Close();
  //for(const auto& h : m_hists) delete h;
}

std::string EfficiencyMM::name() const {  
  return "EfficiencyMM";
}

ProcessCode EfficiencyMM::write(const AlgorithmContext& ctx) {
 

  // using HitsContainer = std::multimap<int long ,ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation>;
  // const auto& inputHits =ctx.eventStore.get<HitsContainer>("hits");

  using PartHitsContainer = std::multimap<int long ,std::vector<ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation>>;
  const auto& inputPartHits =ctx.eventStore.get<PartHitsContainer>("Particles_hits");
  
  //float eta_diff =0.;
  //float phi_diff =0.;

  // Loop on all generated particles
  // -------------------------------
  for(auto& p: inputPartHits){
      //first search for particles of interest: following cuts on pt and nhits also available during 
      //the module map and the graphs creation
      if (p.second.size()<m_cfg.minNHits) continue;
      if (p.second[0].pt_particle<m_cfg.minPt) continue;
      if (p.second[0].barcode>200000) continue;
      
      // Loop on all hits made by the selectec particle
      // ----------------------------------------------
      for (size_t i=0; i<p.second.size()-1; i++) {

        m_n_edges_true++;

        //distribution of particles of interest: one entry per edge
        double phi = Phi(p.second[0].vx_particle,p.second[0].vy_particle);
        th1d_pt->Fill(p.second[0].pt_particle);
        th1d_eta->Fill(p.second[0].eta_particle);
        th1d_phi->Fill(phi);
          /*
          if (fabs(p.second[i].eta_angle - p.second[i+1].eta_angle)>eta_diff){
            std::cout<< p.second[i].eta_angle <<" " << p.second[i+1].eta_angle<<std::endl;
            std::cout<<p.second[i].hit_id <<" " << p.second[i+1].hit_id<<std::endl;
            eta_diff = fabs(p.second[i].eta_angle - p.second[i+1].eta_angle);
          }
          if (fabs(p.second[i].phi_angle - p.second[i+1].phi_angle)>phi_diff){
            phi_diff = fabs(p.second[i].phi_angle - p.second[i+1].phi_angle);
          }
          */
          
        int long m1 = p.second[i].athena_moduleId;
        int long m2 = p.second[i+1].athena_moduleId;

        if( m_modMap->Contains(m1,m2) ){  //false if connection not found

          m_n_edges_inMM++;
            
          th1d_pt_connection -> Fill(p.second[0].pt_particle);
          th1d_eta_connection -> Fill(p.second[0].eta_particle);
          th1d_phi_connection -> Fill(phi); 
            
          float x1 = p.second[i].x;
          float y1 = p.second[i].y;
          float z1 = p.second[i].z;
          float x2 = p.second[i+1].x;
          float y2 = p.second[i+1].y;
          float z2 = p.second[i+1].z;

          double deta = Deta(x1,y1,z1,x2,y2,z2);
          double dphi = Dphi(x1,y1,x2,y2);
          double phi_slope = Phi_slope(x1,y1,x2,y2);
          double z0 = Z0(x1,y1,z1,x2,y2,z2);

          //if(( z0 < m_modMap->At(m1,m2).z0_min || z0 > m_modMap->At(m1,m2).z0_max) && (!isinf(z0)==1)) {
          if(( z0 < m_modMap->At(m1,m2).z0min || z0 > m_modMap->At(m1,m2).z0max)) {
            m_n_edges_fail++;
            ACTS_DEBUG("Event "<<ctx.eventNumber<<" cut by z0 :"<<z0<<" [z0min,z0max]=["<<m_modMap->At(m1,m2).z0min<<","<<m_modMap->At(m1,m2).z0max<<"]");
            continue;
          }
          if(( dphi < m_modMap->At(m1,m2).dphimin || dphi > m_modMap->At(m1,m2).dphimax)) {
            m_n_edges_fail++;
            ACTS_DEBUG("Event "<<ctx.eventNumber<<" cut by dphi :"<<dphi<<" [dphimin,dphimax]=["<<m_modMap->At(m1,m2).dphimin<<","<<m_modMap->At(m1,m2).dphimax<<"]");
            continue;
          }
          //if(( phi_slope < m_modMap->At(m1,m2).phislope_min || phi_slope > m_modMap->At(m1,m2).phislope_max) &&(!(isinf(phi_slope)==1))) {
          if(( phi_slope < m_modMap->At(m1,m2).phiSlopemin || phi_slope > m_modMap->At(m1,m2).phiSlopemax)) {
            m_n_edges_fail++;
            ACTS_DEBUG("Event "<<ctx.eventNumber<<" cut by phiSlope :"<<phi_slope<<" [phiSlopemin,phiSlopemax]=["
              <<m_modMap->At(m1,m2).phiSlopemin<<","<<m_modMap->At(m1,m2).phiSlopemax<<"]");
            continue;
          }
          if(( deta < m_modMap->At(m1,m2).detamin || deta > m_modMap->At(m1,m2).detamax)) {
            m_n_edges_fail++;
            ACTS_DEBUG("Event "<<ctx.eventNumber<<" cut by deta :"<<deta<<" [detamin,detamax]=["<<m_modMap->At(m1,m2).detamin<<","<<m_modMap->At(m1,m2).detamax<<"]");
            continue;
          }
          m_n_edges_pass++;

          //float phi = atan2(p.second[0].vy_particle,p.second[0].vx_particle);
          th1d_pt_pass -> Fill(p.second[0].pt_particle);
          th1d_eta_pass -> Fill(p.second[0].eta_particle);
          th1d_phi_pass -> Fill(phi); 
        }
        else {
          m_n_edges_notInMM++;
          ACTS_VERBOSE("Event "<<ctx.eventNumber<<" cut because module connection <"<<m1<<","<<m2<<"> not present in module map.");
        }
          
      }
  }
  //std::cout<<ctx.eventNumber<<" "<<"eta: "<<eta_diff<< " "<<"phi: "<<phi_diff<<std::endl;
  //std::cout<<ctx.eventNumber<<" "<<"There are "<<nbre_edges<<" true edges expected"<<std::endl;   

  return ProcessCode::SUCCESS;  
}


ProcessCode EfficiencyMM::endRun() {
  ACTS_INFO("--------------------------------------------------------------------------------------");  
  ACTS_INFO("Number of module connections in module map                              : "<<m_modMap->Map().size());
  ACTS_INFO("True edges in the events                                                : "<<m_n_edges_true);
  ACTS_INFO("True edges corresponding to a module connection in the MM               : "<<m_n_edges_inMM);  
  ACTS_INFO("True edges corresponding to a module connection not in the MM           : "<<m_n_edges_notInMM);  
  ACTS_INFO("True edges passing the preselection (in the MM + pass the cuts)         : "<<m_n_edges_pass);
  ACTS_INFO("True edges rejected by the preselection (in the MM but rejected by cuts): "<<m_n_edges_fail);
  ACTS_INFO("Module Map efficiency                                                   : "<<((double)m_n_edges_pass)/m_n_edges_true);
  ACTS_INFO("--------------------------------------------------------------------------------------"); 

  auto path_RootFile = joinPaths(m_cfg.outputDir,m_cfg.outputRootName);// "MMefficiency_on1000to2000.root");
  m_RootFile_MMefficiency = TFile::Open(path_RootFile.c_str(), "RECREATE");

  m_RootFile_MMefficiency->cd();
  th1d_pt -> Write();
  th1d_eta -> Write();
  th1d_phi -> Write();
  th1d_pt_pass -> Write();
  th1d_eta_pass -> Write();
  th1d_phi_pass -> Write();
  th1d_pt_connection -> Write();
  th1d_eta_connection -> Write();
  th1d_phi_connection -> Write();
  m_RootFile_MMefficiency->Close();

  return ProcessCode::SUCCESS;
}
