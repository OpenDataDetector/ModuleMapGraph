// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/ModuleMapCreatorWriter_athenaDataCsv.hpp"
#include "ActsExamples/Io/GraphCreator/EdgeFeatureUtil.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/EventData/Index.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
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

ModuleMapCreatorWriter_athenaDataCsv::ModuleMapCreatorWriter_athenaDataCsv(
				     const ModuleMapCreatorWriter_athenaDataCsv::Config& cfg, Acts::Logging::Level lvl)
  : m_cfg(cfg),
    //m_world(nullptr),
    m_logger(Acts::getDefaultLogger("ModuleMapCreatorWriter_athenaDataCsv", lvl))

{
  std::cout<<"#############"<<"\n"
         <<"Input options: "<<"\n"
         <<"  #cut on pt = "<<m_cfg.minPt<<"\n"
         <<"  #cut on nhits = "<<m_cfg.minNHits<<"\n"
         <<" with cuts ? "<<m_cfg.giveCutsValues<<"\n"
         <<" save TTree? "<<m_cfg.saveModuleLinksTree<<"\n"
         <<std::endl;
  
  // Create the TTree
  if(m_cfg.saveModuleLinksTree){
    m_treeModuleLinks = new TTree("TreeModuleLinks","Tree containing the module links' features");

    //Set up the branch
    m_treeModuleLinks->Branch("Module1",&m_tree_module1,"Module1/L");
    m_treeModuleLinks->Branch("Module2",&m_tree_module2,"Module2/L");
    m_treeModuleLinks->Branch("z0",&m_z0,"z0/D");
    m_treeModuleLinks->Branch("phislope",&m_phislope,"phislope/D");
    m_treeModuleLinks->Branch("deta",&m_deta,"deta/D");
    m_treeModuleLinks->Branch("dphi",&m_dphi,"dphi/D");
    m_treeModuleLinks->Branch("pt",&m_pt,"pt/D");
    m_treeModuleLinks->Branch("r1",&m_r1,"r1/D");
    m_treeModuleLinks->Branch("r2",&m_r2,"r2/D");
    m_treeModuleLinks->Branch("z1",&m_z1,"z1/D");
    m_treeModuleLinks->Branch("z2",&m_z2,"z2/D");
    m_treeModuleLinks->Branch("eta1",&m_eta1,"eta1/D");
    m_treeModuleLinks->Branch("eta2",&m_eta2,"eta2/D");
    m_treeModuleLinks->Branch("phi1",&m_phi1,"phi1/D");
    m_treeModuleLinks->Branch("phi2",&m_phi2,"phi2/D");
    m_treeModuleLinks->Branch("barcode",&m_barcode,"barcode/L");
    m_treeModuleLinks->Branch("nHits",&m_nHits,"nHits/l");

    m_tree_module1=0;
    m_tree_module2=0;
    m_z0=0;
    m_phislope=0;
    m_deta=0;
    m_dphi=0;
    m_pt=0;
    m_r1=0;
    m_r2=0;
    m_z1=0;
    m_z2=0;
    m_eta1=0;
    m_eta2=0;
    m_phi1=0;
    m_phi2=0;
    m_barcode=0;
    m_nHits=0;
  }
  else{
    m_treeModuleLinks = nullptr;
  }

}

ModuleMapCreatorWriter_athenaDataCsv::~ModuleMapCreatorWriter_athenaDataCsv(){
  if(!m_treeModuleLinks) delete m_treeModuleLinks;
}

std::string ModuleMapCreatorWriter_athenaDataCsv::name() const {
  return "ModuleMapCreatorWriter_athenaDataCsv";
}

ProcessCode ModuleMapCreatorWriter_athenaDataCsv::write(const AlgorithmContext& ctx) {
  
  using HitsContainer = std::multimap<int long,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>;
  const auto& inputHits =ctx.eventStore.get<HitsContainer>("hits_PID");
  using PIDsContainer = std::multimap<int long,float>;
  const auto& inputParticles =ctx.eventStore.get<PIDsContainer>("PIDpt");
  using PIDsBarContainer = std::multimap<int long,int long>;
  const auto& inputParticleBarcode =ctx.eventStore.get<PIDsBarContainer>("PIDbarcode");

  // Loop over all particles
  for (auto& particle : inputParticles) {
    
    // cut on pt
    if (particle.second<m_cfg.minPt) continue;
    m_pt = particle.second;

    // cut on barcode (ignore secondaries)
    auto barcode = makeRange(inputParticleBarcode.equal_range(particle.first));
    int long p_barcode=0;
    for(auto& b: barcode) p_barcode = b.second;

    if (p_barcode > 200000) continue;
    m_barcode = p_barcode;
    
    // Preselection on number of hits (at least 2 hits)
    auto hits = makeRange(inputHits.equal_range(particle.first));
    if (hits.size() <2) continue; //remove particles leaving only one hit here (or no hit)
    m_nHits = hits.size();

    //sort hit
    std::vector<ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation> vect_hits;
    for (auto& i : hits) vect_hits.push_back(i.second);
    std::sort( vect_hits.begin( ), vect_hits.end( ),
      []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
      return (std::sqrt(a.x_v*a.x_v+a.y_v*a.y_v+a.z_v*a.z_v) < std::sqrt(b.x_v*b.x_v+b.y_v*b.y_v+b.z_v*b.z_v));
    } );

    //it happens that two hits (or even more) belonging to the same particle are on the same module
    // in that case, as the module map connect a module to another one, one of the hit is removed (the second)
    
    //Not a clean way to do so
    std::vector<size_t> m_iterator_to_delete;
    auto len = vect_hits.size() -1;
    for (size_t i=0; i< len ;i++){
      if (vect_hits[i].athena_moduleId == vect_hits[i+1].athena_moduleId && i< vect_hits.size() -1){
        m_iterator_to_delete.push_back(i+1);
      }
    }
    int offset =0;
    for (auto& it: m_iterator_to_delete){
      vect_hits.erase(vect_hits.begin()+it-offset);
      offset++;
    }
    m_iterator_to_delete.clear();

    //cut on number of hits
    if (vect_hits.size()<m_cfg.minNHits) continue;


    // Module Map creation
    for (size_t hi=0; hi<vect_hits.size()-1; hi++){
      size_t i1=hi;
      size_t i2=hi+1;
      
      int long module1=vect_hits[i1].athena_moduleId;
      int long module2=vect_hits[i2].athena_moduleId;
              
      float x1 = vect_hits[i1].x;
      float y1 = vect_hits[i1].y;
      float z1 = vect_hits[i1].z;
      float x2 = vect_hits[i2].x;
      float y2 = vect_hits[i2].y;
      float z2 = vect_hits[i2].z;

      float deta = Deta(x1,y1,z1,x2,y2,z2);
      float dphi = Dphi(x1,y1,x2,y2);
      float phi_slope = Phi_slope(x1,y1,x2,y2);
      float z0 = Z0(x1,y1,z1,x2,y2,z2);
      
      if(!m_modMap.AddLinkOccurence(module1, module2, z0, dphi, phi_slope, deta)){
        return ProcessCode::ABORT;
      }

      if( m_cfg.saveModuleLinksTree ){
        m_tree_module1 = module1;
        m_tree_module2 = module2;
        m_z0 = z0;
        m_phislope = phi_slope;
        m_deta = deta;
        m_dphi = dphi;
        m_r1 = R(x1,y1);
        m_r2 = R(x1,y2);
        m_z1 = z1;
        m_z2 = z2;
        m_eta1 = Eta(x1,y1,z1);
        m_eta2 = Eta(x2,y2,z2);
        m_phi1 = Phi(x1,y1);
        m_phi2 = Phi(x2,y2);
        m_treeModuleLinks->Fill();
      }
    }
    vect_hits.clear();
  }
 
  return ProcessCode::SUCCESS;
}


ProcessCode ModuleMapCreatorWriter_athenaDataCsv::endRun() {
  
  ACTS_INFO("#module connections : "<<m_modMap.Map().size());

  auto path_RootFile = joinPaths(m_cfg.outputDir, m_cfg.rootName);
  m_RootFile = TFile::Open(path_RootFile.c_str(), "RECREATE");
  m_RootFile->cd();
  m_RootFile->WriteObject(&m_modMap,"ModuleMap");
  if(m_cfg.saveModuleLinksTree) m_treeModuleLinks->Write();
  m_RootFile->Close();
  
  return ProcessCode::SUCCESS;
}
