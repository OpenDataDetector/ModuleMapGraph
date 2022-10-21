// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.


#include "ActsExamples/Io/GraphCreator/EDAgraph.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
//#include <map>
#include "Acts/Utilities/Logger.hpp"

using namespace ActsExamples;


EDAgraph::EDAgraph(const EDAgraph::Config& cfg, Acts::Logging::Level lvl)
  : m_cfg(cfg),
    m_logger(Acts::getDefaultLogger("EDAgraph", lvl))

{

//NOTHING

}

std::string EDAgraph::name() const {  
  return "EDAgraph";
}

ProcessCode EDAgraph::write(const AlgorithmContext& ctx) {
 
    
  using HitsContainer = std::multimap<int long,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>;
  const auto& inputHits =ctx.eventStore.get<HitsContainer>("hits_PID");
  using PIDsContainer = std::multimap<int long,float>;
  const auto& inputParticles =ctx.eventStore.get<PIDsContainer>("PIDpt");
  using PIDsBarContainer = std::multimap<int long,int long>;
  const auto& inputParticleBarcode =ctx.eventStore.get<PIDsBarContainer>("PIDbarcode");


  int nhits_interest = 0;
  int Nhits_same_module = 0;
  int N_TrueEdges_waited = 0;
  for (auto& particle : inputParticles) {
    // cut on pt
    if (particle.second<m_cfg.minPt) continue;

    auto barcode = makeRange(inputParticleBarcode.equal_range(particle.first));
    int long p_barcode=0;
    for(auto& b: barcode) p_barcode = b.second;
    if (p_barcode > 200000) continue;  

    auto hits = makeRange(inputHits.equal_range(particle.first));
    //cuts on nhits
    if (hits.size() <m_cfg.minNHits) continue;
    //turn to vect
    std::vector<ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation> vect_hits;
    for (auto& i : hits) vect_hits.push_back(i.second);
    //sort the vect according to geometry
    std::sort( vect_hits.begin( ), vect_hits.end( ),
      []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
      return (std::sqrt(a.x_v*a.x_v+a.y_v*a.y_v+a.z_v*a.z_v) < std::sqrt(b.x_v*b.x_v+b.y_v*b.y_v+b.z_v*b.z_v));
    } );

    //////////////////////////////////////////////////////////////////////////////////////////////////////////////
    /////////////////////////////////////////////TRUE EDGES CHECK/////////////////////////////////////////////////
    //////////////////////////////////////////////////////////////////////////////////////////////////////////////

    std::vector<size_t> m_iterator_to_delete;
    nhits_interest += vect_hits.size() -1;

    auto len = vect_hits.size() -1;
    for (size_t i=0; i< len ;i++){
      if (vect_hits[i].athena_moduleId == vect_hits[i+1].athena_moduleId){
        m_iterator_to_delete.push_back(i+1);
        Nhits_same_module++;
      }
    }
    int offset =0;
    for (auto& it: m_iterator_to_delete){
      vect_hits.erase(vect_hits.begin()+it-offset);
      offset++;
    }
    m_iterator_to_delete.clear();

    if (vect_hits.size() <m_cfg.minNHits) continue; //number could change, let's still consider only 3 SP tracks
    N_TrueEdges_waited += vect_hits.size() -1;

    //////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////PARTICLES CHECK////////////////////////////////////////////////////
    //////////////////////////////////////////////////////////////////////////////////////////////////////////////

    
    th2d_ptvseta->Fill(particle.second,vect_hits[0].eta_particle);
    th1d_pt->Fill(particle.second);
    th1d_eta->Fill(vect_hits[0].eta_particle);
    float phi = atan2(vect_hits[0].vy_particle,vect_hits[0].vx_particle);
    th1d_phi->Fill(phi);


  }

  std::cout<<"Event "<<ctx.eventNumber<<": there are "<<nhits_interest<<" hits coming from particles of interest."<<std::endl;
  std::cout<<"Event "<<ctx.eventNumber<<": there are "<<Nhits_same_module<<" hits on the same module."<<std::endl;
  std::cout<<"Event "<<ctx.eventNumber<<" expected "<<N_TrueEdges_waited<<" true edges."<<std::endl;

  
  
  return ProcessCode::SUCCESS;
}


ProcessCode EDAgraph::endRun() {

  auto output_tree = joinPaths(m_cfg.outputDir, "control_plot.root");
  TFile *f=TFile::Open(output_tree.c_str(), "RECREATE");
  th2d_ptvseta->Write();
  th1d_eta->Write();
  th1d_pt->Write();
  th1d_phi->Write();
  f->Close();


  return ProcessCode::SUCCESS;
}
