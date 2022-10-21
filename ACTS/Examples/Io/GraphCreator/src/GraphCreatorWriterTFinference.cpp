// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/GraphCreatorWriter.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <dfe/dfe_io_dsv.hpp>
#include <map>
#include <vector>

/******* Test inference *******/
#include <chrono>
//TF librairies
#include <tensorflow/cc/saved_model/loader.h>
#include <tensorflow/cc/saved_model/tag_constants.h>
/****************************/

using namespace ActsExamples;

GraphCreatorWriter::GraphCreatorWriter(
				       const GraphCreatorWriter::Config& cfg, Acts::Logging::Level lvl)
  : m_cfg(cfg),
    m_logger(Acts::getDefaultLogger("GraphCreatorWriter", lvl))

{

std::cout<<"#############"<<"\n"
         <<"Input options: "<<"\n"
         <<"  #module map = "<<m_cfg.inputModuleMap<<"\n"
         <<" true graph ? "<<m_cfg.trueGraph<<"\n"
         <<" save graph ? "<<m_cfg.saveGraph<<"\n"
         <<std::endl;

if ( m_cfg.inputModuleMap.empty() ) {
    throw std::invalid_argument("Missing Module Map");
}


}

std::string GraphCreatorWriter::name() const {  
  return "GraphCreatorWriter";
}

ProcessCode GraphCreatorWriter::write(const AlgorithmContext& ctx) {


  using HitsContainer = GeometryIdMultimap<ActsExamples::CsvHitReader::Hitinformation>;
  const auto& inputHits =ctx.eventStore.get<HitsContainer>("hits");
  
  //********************************
  //
  using namespace tensorflow;
  //nodes
	Tensor T_nodes(DT_FLOAT, TensorShape({200000,3}));
	auto input_t_nodes_mapped = T_nodes.tensor<float, 2>();
	//edges
	Tensor T_edges(DT_FLOAT, TensorShape({2000000, 4}));
	auto input_t_edges_mapped = T_edges.tensor<float, 2>();
	//receivers
	Tensor T_receivers(DT_INT32, TensorShape({2000000}));
	auto input_t_receivers_mapped = T_receivers.tensor<int,1>();
	//senders
	Tensor T_senders(DT_INT32, TensorShape({2000000}));
	auto input_t_senders_mapped = T_senders.tensor<int, 1>();
	//globals
	Tensor T_globals(DT_FLOAT, TensorShape({1,1}));
	auto input_t_globals_mapped = T_globals.tensor<float, 2>();
  //we don't use it so we can fill it now
	input_t_globals_mapped(0,0) = 0.;
	input_t_globals_mapped(0,1) = 0.;
	//n_node
	Tensor T_n_node(DT_INT32, TensorShape({1}));
	auto input_t_n_node_mapped = T_n_node.tensor<int, 1>();
	//n_edge
	Tensor T_n_edge(DT_INT32, TensorShape({1}));
	auto input_t_n_edge_mapped = T_n_edge.tensor<int, 1>();
  //
  //********************************
  //
 
  //Get the root file containing the module map and all cut values
  TFile *root_ModuleMap = TFile::Open(m_cfg.inputModuleMap.c_str(),"READ");
  TTree *tree_ModuleMap = (TTree*)root_ModuleMap->Get("TreeModuleMap");
  //branch variables
  ULong64_t module1, module2;
  unsigned int m_count;
  float z0_min;
  float phislope_min;
  float deta_min;
  float dphi_min;
  float z0_max;
  float phislope_max;
  float deta_max;
  float dphi_max;
  //get branch
  tree_ModuleMap->SetBranchAddress("Module1",&module1);
  tree_ModuleMap->SetBranchAddress("Module2",&module2);
  tree_ModuleMap->SetBranchAddress("Occurrence",&m_count);
  tree_ModuleMap->SetBranchAddress("z0_max",&z0_max);
  tree_ModuleMap->SetBranchAddress("z0_min",&z0_min);
  tree_ModuleMap->SetBranchAddress("phislope_max",&phislope_max);
  tree_ModuleMap->SetBranchAddress("phislope_min",&phislope_min);
  tree_ModuleMap->SetBranchAddress("deta_max",&deta_max);
  tree_ModuleMap->SetBranchAddress("deta_min",&deta_min);
  tree_ModuleMap->SetBranchAddress("dphi_max",&dphi_max);
  tree_ModuleMap->SetBranchAddress("dphi_min",&dphi_min);

  //check purpose
  int true_edges_number = 0;
  //loop over the module map
  typedef boost::unordered_map<uint64_t,int> mapB;
  //std::map<uint64_t,int> hit_to_node;
  mapB hit_to_node;
  mapB is_true_edge;
  int nbre_edges = 0;
  int node1 =0;
  int node2 =0;
  int nbre_nodes=0;

  float r1=-1.;
  float r2=-1.;
  float phi1=-100.;
  float phi2=-100.;
  float r31=-1.;
  float theta11=-100;
  float eta1=-50;
  float r32=-1.;
  float theta22=-100;
  float eta2=-50;
  float dr;
  float dphi;
  float z0;
  float dz;
  float phi_slope;
  float deta;

  for (int connection=0; connection<tree_ModuleMap->GetEntries(); connection++) {
    tree_ModuleMap->GetEntry(connection);

    //TO DO: possibility to cut on volume and or layer

    auto hits1 = makeRange(inputHits.equal_range(module1));
    auto hits2 = makeRange(inputHits.equal_range(module2));

    if (hits1.size()==0 || hits2.size()==0) continue;

    for (auto& i : hits1) {

      r1 = sqrt(i.second.x*i.second.x + i.second.y*i.second.y);
      phi1 = atan2(i.second.y,i.second.x);
      r31 = sqrt(r1*r1 + i.second.z*i.second.z);
      theta11 = acos(i.second.z/r31);
      eta1 = -log(tan(theta11/2.));

      //std::cout<<r1<<" "<<phi1<<std::endl;
      /*
      auto hit1_in_graph = hit_to_node.find(i.second.hit_id);

      if (hit1_in_graph != hit_to_node.end()){
        node1= hit1_in_graph->second;
        //std::cout<<i.second.hit_id<<" "<<hit1_in_graph->first<<std::endl;
        //std::cout<<r1<<" "<<phi1<<std::endl;
        r1=input_t_nodes_mapped(node1,0)*1000. ;
        phi1 = input_t_nodes_mapped(node1,1)*TMath::Pi() ;
        //std::cout<<r1<<" "<<phi1<<std::endl;
        //std::cout<<phi1<<" "<<atan2(i.second.y,i.second.x)<<std::endl;
      }else{
        r1 = sqrt(i.second.x*i.second.x + i.second.y*i.second.y);
        phi1 = atan2(i.second.y,i.second.x);
        }
      //std::cout<<r1<<" "<<phi1<<std::endl;
      */
      for (auto& ii : hits2) {
        //applied cuts and compute geometric information
        //double for precision purpose
        
        //std::cout<<r1<<phi1<<std::endl;
        
        r2 = sqrt(ii.second.x*ii.second.x + ii.second.y*ii.second.y);
        dr = r2 - r1; //can be = 0, in that case it pass all cuts
        dz = ii.second.z - i.second.z;
        z0 = i.second.z - r1 * dz / dr; 
        if ( (z0<z0_min || z0>z0_max) && (isinf(z0)!=1) ) continue; 

        
        phi2 = atan2(ii.second.y,ii.second.x);
        dphi = phi2 - phi1;
        if (dphi>TMath::Pi()) dphi-=2*TMath::Pi();
        if (dphi<-TMath::Pi()) dphi+=2*TMath::Pi();
        if (dphi<dphi_min || dphi>dphi_max) continue;
        
        phi_slope = dphi / dr;
        if ( (phi_slope<phislope_min || phi_slope>phislope_max) && (isinf(phi_slope)!=1) ) continue;
        
        r32 = sqrt(r2*r2 + ii.second.z*ii.second.z);
        theta22 = acos(ii.second.z/r32);
        eta2 = -log(tan(theta22/2.));

        deta = eta1 - eta2;
        if (deta<deta_min || deta>deta_max) continue;

        //Turn into graph format
        //Node creation
        
        auto hit1_in_graph = hit_to_node.find(i.second.hit_id);
		    if (hit1_in_graph == hit_to_node.end()){
          //TO DO: recuperer les hit ids
          hit_to_node[i.second.hit_id]=nbre_nodes;
          node1=nbre_nodes;
          input_t_nodes_mapped(node1,0) = r1/1000.; //r
		      input_t_nodes_mapped(node1,1) = phi1/TMath::Pi(); //phi
		      input_t_nodes_mapped(node1,2) = i.second.z/1000.; //z
          //std::cout<<node1<<std::endl;
          nbre_nodes++;
        }else{
          node1= hit1_in_graph->second;
        }
        
        auto hit2_in_graph = hit_to_node.find(ii.second.hit_id);
		    if (hit2_in_graph == hit_to_node.end()){
          hit_to_node[ii.second.hit_id]=nbre_nodes;
          node2 = nbre_nodes;
          input_t_nodes_mapped(node2,0) = r2/1000.; //r
		      input_t_nodes_mapped(node2,1) = phi2/TMath::Pi(); //phi
		      input_t_nodes_mapped(node2,2) = ii.second.z/1000.; //z
          nbre_nodes++;
        }else{
          node2= hit2_in_graph->second;
        }
        
        //Edge creation
        input_t_edges_mapped(nbre_edges, 0) = deta; //deta
		    input_t_edges_mapped(nbre_edges, 1) = dphi ; //dphi
		    input_t_edges_mapped(nbre_edges, 2) = dr ; //dr
		    input_t_edges_mapped(nbre_edges, 3) = dz ;
        input_t_receivers_mapped(nbre_edges) = node2;
        input_t_senders_mapped(nbre_edges) = node1;
        is_true_edge[nbre_edges]=0;
        

        
        if (m_cfg.trueGraph){
          //Check if the edge is a true one
          if (i.second.particle_id == ii.second.particle_id && i.second.nhit_particle>2 && i.second.pt_particle>0.5){
            if ((i.second.index+1==ii.second.index) || (i.second.index-1==ii.second.index)) {
              //G_true[e_t].is_segment_true=1;
              true_edges_number++;
              is_true_edge[nbre_edges]=1;
            }
          }
        }
      nbre_edges++;
      }
    }
  }


  root_ModuleMap->Close();
  input_t_n_edge_mapped(0) = nbre_edges;
  input_t_n_node_mapped(0) = hit_to_node.size();

  T_nodes = T_nodes.Slice(0,hit_to_node.size());
  T_edges = T_edges.Slice(0,nbre_edges-1);
  T_receivers = T_receivers.Slice(0,nbre_edges-1);
  T_senders = T_senders.Slice(0,nbre_edges-1);

  std::cout<<"There are "<<nbre_edges<<" edges"<<std::endl;
  std::cout<<"There are "<<true_edges_number<<" true edges"<<std::endl;
  std::cout<<"There are "<<hit_to_node.size()<<" nodes"<<std::endl;
  
  //
  //Load model and run inference with TF
  //
  std::vector<std::string> outputLayer = {{"StatefulPartitionedCall:1"}};
	std::vector<std::pair<std::string, tensorflow::Tensor>> input = {
		{"inputs_tr_inputs_tr:0",T_nodes},
		{"inputs_tr_inputs_tr_1:0",T_edges},
		{"inputs_tr_inputs_tr_2:0",T_receivers},
		{"inputs_tr_inputs_tr_3:0",T_senders},
		{"inputs_tr_inputs_tr_4:0",T_globals},
		{"inputs_tr_inputs_tr_5:0",T_n_node},
		{"inputs_tr_inputs_tr_6:0",T_n_edge}
	};

  std::vector<tensorflow::Tensor> predictions;
	// Load model (example from https://medium.com/analytics-vidhya/inference-tensorflow2-model-in-c-aa73a6af41cf)

	std::string export_dir="/sps/l2it/crougier/testing_zone/GNN/training/model/sonnettest/";
	tensorflow::SavedModelBundleLite model_bundle;
	tensorflow::SessionOptions session_options = tensorflow::SessionOptions();
	tensorflow::RunOptions run_options = tensorflow::RunOptions();

  //tensorflow::ConfigProto & conf = session_options.config;
  //tensorflow::ConfigProto & session_options.conf;
	//conf.set_intra_op_parallelism_threads(1);
	//conf.set_inter_op_parallelism_threads(1);
	//conf.set_use_per_session_threads(false);
  

	tensorflow::Status status = LoadSavedModel(session_options, run_options, export_dir, {tensorflow::kSavedModelTagServe}, &model_bundle);
	if (status.ok()){
		std::cout<<"\nModel loaded successfully...\n"<<std::endl;
	}
	else {
		std::cout<<"\nError in loading model\n"<<std::endl;
	}

  std::cout<<"Running inference..."<<std::endl;
  	auto start = std::chrono::high_resolution_clock::now();
	tensorflow::Status runStatus = model_bundle.GetSession()->Run(input, outputLayer, {}, &predictions);
	if (!runStatus.ok()) {
    	LOG(ERROR) << "Running model failed: " << runStatus;
    throw std::invalid_argument("Running model failed");
  }
	auto stop = std::chrono::high_resolution_clock::now();
  	auto duration = std::chrono::duration_cast<std::chrono::seconds>(stop-start);
  	std::cout<<"Inference done in "<<duration.count()<< "sec."<<std::endl;

	//std::cout<<predictions.size()<<std::endl;
	//std::cout<<predictions[0].shape()<<std::endl;
  //std::cout<<"coucou"<<std::endl;
	auto output = predictions[0].tensor<float,2>();
  //std::cout<<predictions[0].shape().dim_size(0)<<std::endl;
  //std::cout<<predictions[0].shape().dim_size(1)<<std::endl;
  //std::cout<<"coucou"<<std::endl;
  float true_p=0;
  float false_p=0;
  float true_n=0;
  float false_n=0;

	for(int i=0; i<nbre_edges-1; i++){
    //std::cout<<is_true_edge[i]<<std::endl;
		//
    if (output(i,0) >= 0.8){
      //std::cout<<is_true_edge[i]<<std::endl;
      //std::cout<<output(i,0)<<std::endl;
      if (is_true_edge[i] == 1){
        true_p++;
      }else{
        false_p++;
      }
    }else{
      if (is_true_edge[i] == 1){
        false_n++;
      }else{
        true_n++;
      }
    }
	}

  std::cout<<true_p<<" "<<false_p<<std::endl;
  std::cout<<false_n<<" "<<true_n<<std::endl;

  //std::cout<<true_p+false_p+false_n+true_n<<std::endl;

  std::cout<<"Efficiency "<< true_p/(true_p+false_n)<<std::endl;
  std::cout<<"Purity "<<true_p/(true_p+false_p) <<std::endl;
  
	model_bundle.GetSession()->Close();
  
  
  return ProcessCode::SUCCESS;
}

ProcessCode GraphCreatorWriter::endRun() {

  return ProcessCode::SUCCESS;
}