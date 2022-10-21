// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/Csv/CsvOptionsReader.hpp"

#include <boost/program_options.hpp>

ActsExamples::CsvParticleReader::Config
ActsExamples::Options::readCsvParticleReaderConfig(const Variables& vm) {
  ActsExamples::CsvParticleReader::Config cfg;
  if (not vm["input-dir"].empty()) {
    cfg.inputDir = vm["input-dir"].as<std::string>();
  }
  return cfg;
}

ActsExamples::CsvSimHitReader::Config
ActsExamples::Options::readCsvSimHitReaderConfig(const Variables& vm) {
  ActsExamples::CsvSimHitReader::Config cfg;
  if (not vm["input-dir"].empty()) {
    cfg.inputDir = vm["input-dir"].as<std::string>();
  }
  return cfg;
}

ActsExamples::CsvMeasurementReader::Config
ActsExamples::Options::readCsvMeasurementReaderConfig(const Variables& vm) {
  ActsExamples::CsvMeasurementReader::Config cfg;
  if (not vm["input-dir"].empty()) {
    cfg.inputDir = vm["input-dir"].as<std::string>();
  }
  return cfg;
}

ActsExamples::CsvPlanarClusterReader::Config
ActsExamples::Options::readCsvPlanarClusterReaderConfig(const Variables& vm) {
  ActsExamples::CsvPlanarClusterReader::Config cfg;
  if (not vm["input-dir"].empty()) {
    cfg.inputDir = vm["input-dir"].as<std::string>();
  }
  return cfg;
}


ActsExamples::CsvHitReader::Config
ActsExamples::Options::readCsvHitReaderConfig(const Variables& vm) {
  ActsExamples::CsvHitReader::Config cfg;
  if (not vm["input-dir"].empty()) {
    cfg.inputDir = vm["input-dir"].as<std::string>();
  }
  return cfg;
}

ActsExamples::CsvHitReader_athenaDataCsv::Config
ActsExamples::Options::readCsvHitReaderConfig_athenaDataCsv(const Variables& vm) {
  ActsExamples::CsvHitReader_athenaDataCsv::Config cfg;
  if (not vm["input-dir"].empty()) {
    cfg.inputDir = vm["input-dir"].as<std::string>();
  }
  return cfg;
}

ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Config
ActsExamples::Options::readCsvHitReaderConfig_athenaDataCsv_graphCreation(const Variables& vm) {
  ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Config cfg;
  if (not vm["input-dir"].empty()) {
    cfg.inputDir = vm["input-dir"].as<std::string>();
  }
  return cfg;
}

ActsExamples::CsvParticleReader_athenaDataCsv::Config
ActsExamples::Options::readCsvParticleReaderConfig_athenaDataCsv(const Variables& vm) {
  ActsExamples::CsvParticleReader_athenaDataCsv::Config cfg;
  if (not vm["input-dir"].empty()) {
    cfg.inputDir = vm["input-dir"].as<std::string>();
  }
  return cfg;
}


ActsExamples::CsvPredictedTrackReader::Config
ActsExamples::Options::readCsvPredictedTrackReaderConfig(const Variables& vm) {
  ActsExamples::CsvPredictedTrackReader::Config cfg;
  if (not vm["input-dir"].empty()) {
    cfg.inputDir = vm["input-dir"].as<std::string>();
  }
  return cfg;
}
