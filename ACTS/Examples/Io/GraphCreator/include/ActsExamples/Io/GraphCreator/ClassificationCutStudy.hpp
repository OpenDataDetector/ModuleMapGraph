// This file is part of the Acts project.
//
// Copyright (C) 2017-2018 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#pragma once

#include <Acts/Utilities/Logger.hpp>
#include "ActsExamples/Framework/IWriter.hpp"
#include "ActsExamples/Io/GraphCreator/ModuleMap.hpp"
#include "ActsExamples/Io/GraphCreator/GraphsReader.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv_graphCreation.hpp"
#include <limits>
#include <TFile.h>
#include <TTree.h>
#include <map>

namespace Acts {
  class TrackingVolume;
}

namespace ActsExamples {

class ClassificationCutStudy : public IWriter {
 public:
  
  struct Config {
    /// The tracking geometry that is used to build the list of modules.
    /// Where to place output files.
    std::string outputDir;
    std::string inputDir;
    
  };

  /// Construct the module links writer.
  ///
  /// @param cfg is the configuration object
  /// @param lvl is the logging level
  ClassificationCutStudy(const Config& cfg, Acts::Logging::Level lvl);
  std::string name() const final override;
  ProcessCode write(const AlgorithmContext& context) final override;
  ProcessCode endRun() final override;

  private:
    Config m_cfg;
    std::unique_ptr<const Acts::Logger> m_logger;
    const Acts::Logger& logger() const { return *m_logger; }
    std::vector<std::vector<float>> computeMetrics_scoreDependant(std::vector<float> solutions, std::vector<float> predictions);
    std::vector< std::map<int,std::vector<std::vector<float>>>> m_thread_safe_results;
    std::vector<std::vector<std::vector<float>>> true_classification;//vector event(vector region(vector classification true))
    std::vector<std::vector<std::vector<float>>> fake_classification;//vector event(vector region(vector classification fake))

    TH1D th1d_true_classification[16]; 
    TString th1d_string_true_classification="th1d_true_classification";

    TH1D th1d_fake_classification[16]; 
    TString th1d_string_fake_classification="th1d_fake_classification";

    TH2D* th2d_r_z_true;
    TH2D* th2d_r_z_fake;
    TH2D* th2d_r_z_mask;
    TH2D* th2d_r_z_nEntries_true;
    TH2D* th2d_r_z_nEntries_fake;
    TH2D* th2d_r_z_nEntries_mask;
    TH2D* th2d_r_z_trueZoom;
    TH2D* th2d_r_z_fakeZoom;
    TH2D* th2d_r_z_maskZoom;
    TH2D* th2d_r_z_nEntriesZoom_true;
    TH2D* th2d_r_z_nEntriesZoom_fake;
    TH2D* th2d_r_z_nEntriesZoom_mask;
    
    TH2D* th2d_score_vs_pt_mask;
};

int define_zone(ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation source, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation target);
int define_zone(ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation source, ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation target);
}

inline int ActsExamples::define_zone(ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation source, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation target){

    // the two nodes are in the same region
    if ((source.hardware == target.hardware) &&
        (source.barrel_or_endcap == target.barrel_or_endcap) ) {
        //same region
        if (source.hardware == "PIXEL" && source.barrel_or_endcap == -2) {return 1;}
        if (source.hardware == "PIXEL" && source.barrel_or_endcap == 0) {return 2;}
        if (source.hardware == "PIXEL" && source.barrel_or_endcap == 2) {return 3;}
        if (source.hardware == "STRIP" && source.barrel_or_endcap == -2) {return 4;}
        if (source.hardware == "STRIP" && source.barrel_or_endcap == 0) {return 5;}
        if (source.hardware == "STRIP" && source.barrel_or_endcap == 2) {return 6;}
    } 
    // the two nodes are not in the same region but on the same sub-detector
    else if ((source.hardware == target.hardware)){
        if (source.hardware == "PIXEL"){
            if ( (source.barrel_or_endcap == -2 && target.barrel_or_endcap == 0) ||
                    (target.barrel_or_endcap == -2 && source.barrel_or_endcap == 0) ) {return 7;}
            else if ( (source.barrel_or_endcap == 2 && target.barrel_or_endcap == 0) ||
                    (target.barrel_or_endcap == 2 && source.barrel_or_endcap == 0) ) {return 8;}
            else{return 0;}
        }else if (source.hardware == "STRIP"){ 
            if ( (source.barrel_or_endcap == -2 && target.barrel_or_endcap == 0) ||
                    (target.barrel_or_endcap == -2 && source.barrel_or_endcap == 0) ) {return 9;}
            else if ( (source.barrel_or_endcap == 2 && target.barrel_or_endcap == 0) ||
                    (target.barrel_or_endcap == 2 && source.barrel_or_endcap == 0) ) {return 10;}
            else{return 0;}
        }else{return 0;}
    }
    //not the same region neither the same sub-detector but the same barrel or endcaps
    else if (source.barrel_or_endcap == target.barrel_or_endcap){
        if (source.barrel_or_endcap==0){return 11;}
        else if (source.barrel_or_endcap==2){return 12;}
        else if (source.barrel_or_endcap==-2){return 13;}
        else {return 0;}
    }else if ( (source.barrel_or_endcap ==0 && source.hardware == "PIXEL") ||
                (target.barrel_or_endcap ==0 && target.hardware == "PIXEL") )  {
        if ((source.barrel_or_endcap ==2 && source.hardware == "STRIP") ||
                (target.barrel_or_endcap ==2 && target.hardware == "STRIP")){return 14;}
        else if ((source.barrel_or_endcap ==-2 && source.hardware == "STRIP") ||
                (target.barrel_or_endcap ==-2 && target.hardware == "STRIP")){return 15;}
    }
    else {return 0;}
    
}


inline int ActsExamples::define_zone(ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation source, ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation target){

    // the two nodes are in the same region
    if ((source.hardware == target.hardware) &&
        (source.barrel_or_endcap == target.barrel_or_endcap) ) {
        //same region
        if (source.hardware == "PIXEL" && source.barrel_or_endcap == -2) {return 1;}
        if (source.hardware == "PIXEL" && source.barrel_or_endcap == 0) {return 2;}
        if (source.hardware == "PIXEL" && source.barrel_or_endcap == 2) {return 3;}
        if (source.hardware == "STRIP" && source.barrel_or_endcap == -2) {return 4;}
        if (source.hardware == "STRIP" && source.barrel_or_endcap == 0) {return 5;}
        if (source.hardware == "STRIP" && source.barrel_or_endcap == 2) {return 6;}
    } 
    // the two nodes are not in the same region but on the same sub-detector
    else if ((source.hardware == target.hardware)){
        if (source.hardware == "PIXEL"){
            if ( (source.barrel_or_endcap == -2 && target.barrel_or_endcap == 0) ||
                    (target.barrel_or_endcap == -2 && source.barrel_or_endcap == 0) ) {return 7;}
            else if ( (source.barrel_or_endcap == 2 && target.barrel_or_endcap == 0) ||
                    (target.barrel_or_endcap == 2 && source.barrel_or_endcap == 0) ) {return 8;}
            else{return 0;}
        }else if (source.hardware == "STRIP"){ 
            if ( (source.barrel_or_endcap == -2 && target.barrel_or_endcap == 0) ||
                    (target.barrel_or_endcap == -2 && source.barrel_or_endcap == 0) ) {return 9;}
            else if ( (source.barrel_or_endcap == 2 && target.barrel_or_endcap == 0) ||
                    (target.barrel_or_endcap == 2 && source.barrel_or_endcap == 0) ) {return 10;}
            else{return 0;}
        }else{return 0;}
    }
    //not the same region neither the same sub-detector but the same barrel or endcaps
    else if (source.barrel_or_endcap == target.barrel_or_endcap){
        if (source.barrel_or_endcap==0){return 11;}
        else if (source.barrel_or_endcap==2){return 12;}
        else if (source.barrel_or_endcap==-2){return 13;}
        else {return 0;}
    }else if ( (source.barrel_or_endcap ==0 && source.hardware == "PIXEL") ||
                (target.barrel_or_endcap ==0 && target.hardware == "PIXEL") )  {
        if ((source.barrel_or_endcap ==2 && source.hardware == "STRIP") ||
                (target.barrel_or_endcap ==2 && target.hardware == "STRIP")){return 14;}
        else if ((source.barrel_or_endcap ==-2 && source.hardware == "STRIP") ||
                (target.barrel_or_endcap ==-2 && target.hardware == "STRIP")){return 15;}
    }
    else {return 0;}
    
}



inline std::vector<std::vector<float>> ActsExamples::ClassificationCutStudy::computeMetrics_scoreDependant(std::vector<float> solutions, std::vector<float> predictions){


    std::vector<std::vector<float>> efficiency_purity_scoreDependant;

    for (int score = 0; score<101; score++){
        
        int n_true = 0;
        int n_falsePositive = 0;
        int n_truePositive = 0;
        for(int i =0; i<solutions.size(); i++){
            if (solutions[i] == 1){
                n_true++;
                if (predictions[i] > score / 100.){
                    n_truePositive++;
                }
            }
            if ((predictions[i] > score / 100.) && (solutions[i] == 0)) {
                n_falsePositive++;
            }
        }
        
        float efficiency = float(n_truePositive)/n_true;
        float purity = float(n_true)/ (n_true + n_falsePositive);

        std::vector<float> metrics{efficiency,purity};
        efficiency_purity_scoreDependant.push_back(metrics);
        
    }

    return efficiency_purity_scoreDependant;
}