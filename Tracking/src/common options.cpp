// This file is part of the Acts project.
//
// Copyright (C) 2019-2021 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#ifndef __common_options_hpp
#include "../include/common options.hpp"
#endif

//#include "/sps/l2it/collard/ACTS/Core/include/Acts/Utilities/Helpers.hpp"
// #include "/sps/l2it/collard/Acts/Examples/Utilities/Options.hpp"

// using namespace boost::program_options;


//=====Private methods for options===========================================


//=====Public methods for options============================================


//-------------------------------------------------------------------------------
common_options::common_options (boost::program_options::options_description& opt)
//-------------------------------------------------------------------------------
{
  opt.add_options() ("help,h", "Produce help message");
  opt.add_options() ("loglevel,l", value<size_t>()->default_value(2), "The output log level. Please set the wished number (0 = VERBOSE, 1 = "  "DEBUG, 2 = INFO, 3 = WARNING, 4 = ERROR, 5 = FATAL).");
  opt.add_options() ("response-file", value<std::string>()->default_value(""), "Configuration file (response file) replacing command line options.");
}


//-------------------------------------------------------------------------------------------
void common_options::add_sequencer_options (boost::program_options::options_description& opt)
//-------------------------------------------------------------------------------------------
{ // sequencer options
  opt.add_options() ("events,n", value<size_t>(), "The number of events to process. If not given, all " "available events will be processed.")
                    ("skip", value<size_t>()->default_value(0), "The number of events to skip")
                    ("jobs,j", value<int>()->default_value(-1), "Number of parallel jobs, negative for automatic.");
}


//---------------------------------------------------------------------------------------
void common_options::add_input_options (boost::program_options::options_description& opt)
//---------------------------------------------------------------------------------------
{
  // Add specific options for this example
  opt.add_options() ("input-dir", value<std::string>()->default_value(""), "Input directory location.")
                    ("input-files", value<std::vector<std::string>>(), "Input files, can occur multiple times.")
                    ("input-root", value<bool>()->default_value(false), "Switch on to read '.root' file(s).")
                    ("input-csv", value<bool>()->default_value(false), "Switch on to read '.csv' file(s).")
                    ("input-obj", value<bool>()->default_value(false), "Switch on to read '.obj' file(s).")
                    ("input-json", value<bool>()->default_value(false), "Switch on to read '.json' file(s).");
}


//--------------------------------------------------------------------------------------------------------------------------
void common_options::add_output_options (boost::program_options::options_description& opt, const output_format& formatFlags)
//--------------------------------------------------------------------------------------------------------------------------
{
  // Add specific options for this example
  opt.add_options() ("output-dir", value<std::string>()->default_value(""), "Output directory location.");

  switch (formatFlags)
  { 
    case output_format::Root:
    opt.add_options() ("output-root", bool_switch(), "Switch on to write '.root' output file(s).");
    break;
 
    case output_format::Csv:
     opt.add_options() ("output-csv", bool_switch(), "Switch on to write '.csv' output file(s).");
    break;

    case output_format::Obj:
      opt.add_options() ("output-obj", bool_switch(), "Switch on to write '.obj' ouput file(s).");
    break;

    case output_format::Json:
      opt.add_options() ("output-json", bool_switch(), "Switch on to write '.json' ouput file(s).");
    break;

    case output_format::Txt:
      opt.add_options() ("output-txt", bool_switch(), "Switch on to write '.txt' ouput file(s).");
      break;

    default:
      cout << "Unknown file format" << endl;
      exit(0);
    break;
   }
}
/*
  if (formatFlags == output_format::Root)
    opt.add_options() ("output-root", bool_switch(), "Switch on to write '.root' output file(s).");

  if (formatFlags & output_format::Csv) == output_format::Csv)
    opt.add_options() ("output-csv", bool_switch(), "Switch on to write '.csv' output file(s).");

  if (formatFlags & OutputFormat::Obj) == OutputFormat::Obj)
    opt.add_options() ("output-obj", bool_switch(), "Switch on to write '.obj' ouput file(s).");

  if (formatFlags & OutputFormat::Json) == OutputFormat::Json)
    opt.add_options() ("output-json", bool_switch(), "Switch on to write '.json' ouput file(s).");

  if (formatFlags & OutputFormat::Txt) == OutputFormat::Txt)
    opt.add_options() ("output-txt", bool_switch(), "Switch on to write '.txt' ouput file(s).");
*/


//------------------------------------------------------------------------------------------------
void common_options::add_random_numbers_options (boost::program_options::options_description& opt)
//------------------------------------------------------------------------------------------------
{
  opt.add_options() ("rnd-seed", value<uint64_t>()->default_value(1234567890u), "Random numbers seed.");
}


//------------------------------------------------------------------------------------------
void common_options::add_geometry_options (boost::program_options::options_description& opt)
//------------------------------------------------------------------------------------------
{
  opt.add_options() ("geo-surface-loglevel", value<size_t>()->default_value(3), "The outoput log level for the surface building.")
                    ("geo-layer-loglevel", value<size_t>()->default_value(3), "The output log level for the layer building.")
                    ("geo-volume-loglevel", value<size_t>()->default_value(3), "The output log level for the volume building.");
}

//------------------------------------------------------------------------------------------
void common_options::add_material_options (boost::program_options::options_description& opt)
//------------------------------------------------------------------------------------------
{
  opt.add_options() ("mat-input-type", value<std::string>()->default_value("build"), "The way material is loaded: 'none', 'build', 'proto', 'file'.")
                    ("mat-input-file", value<std::string>()->default_value(""), "Name of the material map input file, supported: '.json' or '.root'.")
                    ("mat-output-file", value<std::string>()->default_value(""), "Name of the material map output file (without extension).")
                    ("mat-output-sensitives", value<bool>()->default_value(true), "Write material information of sensitive surfaces.")
                    ("mat-output-approaches", value<bool>()->default_value(true), "Write material information of approach surfaces.")
                    ("mat-output-representing", value<bool>()->default_value(true), "Write material information of representing surfaces.")
                    ("mat-output-boundaries", value<bool>()->default_value(true), "Write material information of boundary surfaces.")
                    ("mat-output-volumes", value<bool>()->default_value(true), "Write material information of volumes.")
                    ("mat-output-dense-volumes", value<bool>()->default_value(false), "Write material information of dense volumes.")
                    ("mat-output-allmaterial", value<bool>()->default_value(false), "Add protoMaterial to all surfaces and volume for the mapping.");
}


//---------------------------------------------------------------------------------------
void common_options::add_graph_options (boost::program_options::options_description& opt)
//---------------------------------------------------------------------------------------
{
  using boost::program_options::value;

  opt.add_options () ("input-graph", value<string>(), "Directory of the predicted graphs in graphML .txt format");
  opt.add_options () ("min-pt-cut", value<float>()->default_value(0.), "Min cut on the generated particles");
  opt.add_options () ("min-nhits", value<long unsigned int>()->default_value(2), "Min cut of number of hits of generated particles");
  opt.add_options () ("root-filename", value<string>(), "Name of the root file");
  opt.add_options () ("give-cut-values", value<bool>()->default_value("False"), "Give cuts values");
  opt.add_options () ("input-module-map", value<string>(), "Name of the root file");
  opt.add_options () ("output-df-name", value<string>(), "Name of the dataframe containing a module map");
  opt.add_options () ("dump-MM-in-df", value<bool>(), "Name of the dataframe containing a module map");
  opt.add_options () ("control-plot-MM", value<bool>(), "Do control plot on the Module Map");
  opt.add_options () ("study-cuts-MM", value<bool>(), "Study the Module Map cuts");
  opt.add_options () ("name-info-geometry", value<std::string>(), "Name of geometry file with Geo ID information");
  opt.add_options () ("give-true-graph", value<bool>()->default_value("False"), "Give true graph");
  opt.add_options () ("save-graph-on-disk", value<bool>()->default_value("False"), "Save graph on disk");
  opt.add_options () ("MapOrGraph", value<string>()->default_value("ModuleMap"), "Choose which script to run");
  opt.add_options () ("output-root-name", value<string>()->default_value("efficiency.root"), "Name of the root file containing the MM efficiency");
  opt.add_options () ("input-predictedTrack-dir", value<string>(), "Name of the directory containing the predicted tracks");
  opt.add_options () ("save-modlinks-tree", value<bool>()->default_value("False"), "Save module links TTree in Module Map ouput file");
  opt.add_options () ("phi-slice", value<bool>()->default_value("False"), "Create a slice in phi");
  opt.add_options () ("cut1-phi-slice", value<float>()->default_value(0.), "Lower value of the phi cut");
  opt.add_options () ("cut2-phi-slice", value<float>()->default_value(0.), "Upper value of the phi cut");
  opt.add_options () ("eta-region", value<bool>()->default_value("False"), "Create a reduced graph by appliying an eta cut");
  opt.add_options () ("cut1-eta", value<float>()->default_value(0.), "Lower value of the eta cut");
  opt.add_options () ("cut2-eta",value<float>()->default_value(0.), "Upper value of the eta cut");
  opt.add_options () ("not-follow-electron", value<bool>()->default_value(false), "boolean, whether or not to follow electrons");
  opt.add_options () ("only-this-pdgID", value<int>()->default_value(-1), "If value != 1, only compute efficiency for this kind of pdgID particle");
  opt.add_options () ("isML", value<bool>(), "Metric Learning used to create the graphs");
  opt.add_options () ("isMM", value<bool>(), "Module Map used to create the graphs");
  opt.add_options () ("maxEventId", value<int>(), "Maximun event id to consider");
  opt.add_options () ("minEventId",value<int>(), "Minimum event id to consider");
}


//----------------------------------------------------------------------------------------------------------------------------------------------------------
boost::program_options::variables_map common_options::parse (const boost::program_options::options_description& opt, int argc, char* argv[]) noexcept(false)
//----------------------------------------------------------------------------------------------------------------------------------------------------------
{
  variables_map vm;
  store (command_line_parser (argc, argv).options(opt).run(), vm);
  boost::program_options::notify (vm);

  if (vm.count ("response-file") and not vm["response-file"].template as<string>().empty())
    { // Load the file and tokenize it
      ifstream ifs (vm["response-file"].as<string>().c_str());
      if (!ifs)
        throw (system_error (error_code(), "Could not open response file."));

      // Read the whole file into a string
      stringstream ss;
      ss << ifs.rdbuf();
      string rString = ss.str();
      vector<string> args;
      const regex rgx("[ \t\r\n\f]");
      sregex_token_iterator iter (rString.begin(), rString.end(), rgx, -1);
      sregex_token_iterator end;


      for (; iter != end; ++iter)
        if (!string(*iter).empty())
          args.push_back (*iter);

      // Parse the file and store the options
      store (command_line_parser(args).options(opt).run(), vm);
    }

  // Automatically handle help
  if (vm.count("help"))
    { cout << opt << endl;
      vm.clear();
    }

  return vm;
}

/*
Acts::Logging::Level common_options::read_log_level (const boost::program_options::variables_map& vm)
{
  return Acts::Logging::Level (vm["loglevel"].as<size_t>());
}


ActsExamples::Sequencer::Config common_options::read_sequencer_config (const boost::program_options::variables_map& vm)
  {
    ActsExamples::Sequencer::Config cfg;
    cfg.skip = vm["skip"].as<size_t>();
    if (not vm["events"].empty())
      cfg.events = vm["events"].as<size_t>();
    cfg.logLevel = read_log_level (vm);
    cfg.numThreads = vm["jobs"].as<int>();
    if (!vm["output-dir"].empty())
      cfg.outputDir = vm["output-dir"].as<std::string>();

  return cfg;
}
*/


//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

/*
void ActsExamples::Options::addOutputOptions(
    boost::program_options::options_description& opt,
    OutputFormat formatFlags) {
  // Add specific options for this example
  cout << "format flag = " << ACTS_CHECK_BIT(formatFlags, OutputFormat::Root) << endl;

  opt.add_options()("output-dir", value<std::string>()->default_value(""),
                    "Output directory location.");

  if (ACTS_CHECK_BIT(formatFlags, OutputFormat::Root))
    { cout << "root file format" << endl;
      opt.add_options()("output-root", bool_switch(),
                      "Switch on to write '.root' output file(s).");
    } 

  if (ACTS_CHECK_BIT(formatFlags, OutputFormat::Csv))
    { cout << "CSV file format" << endl;
      opt.add_options()("output-csv", bool_switch(),
                      "Switch on to write '.csv' output file(s).");
    }

  if (ACTS_CHECK_BIT(formatFlags, OutputFormat::Obj))
    { cout << "Obj file format" << endl;
      opt.add_options()("output-obj", bool_switch(),
                      "Switch on to write '.obj' ouput file(s).");
    }

  if (ACTS_CHECK_BIT(formatFlags, OutputFormat::Json))
    { cout << "Json file format" << endl;
      opt.add_options()("output-json", bool_switch(),
                      "Switch on to write '.json' ouput file(s).");
    }

  if (ACTS_CHECK_BIT(formatFlags, OutputFormat::Txt))
    { cout << "Txt file format" << endl;
      opt.add_options()("output-txt", bool_switch(),
                      "Switch on to write '.txt' ouput file(s).");
    }
}


Acts::Logging::Level ActsExamples::Options::readLogLevel(
    const boost::program_options::variables_map& vm) {
  return Acts::Logging::Level(vm["loglevel"].as<size_t>());
}

ActsExamples::Sequencer::Config ActsExamples::Options::readSequencerConfig(
    const boost::program_options::variables_map& vm) {
  Sequencer::Config cfg;
  cfg.skip = vm["skip"].as<size_t>();
  if (not vm["events"].empty()) {
    cfg.events = vm["events"].as<size_t>();
  }
  cfg.logLevel = readLogLevel(vm);
  cfg.numThreads = vm["jobs"].as<int>();
  if (not vm["output-dir"].empty()) {
    cfg.outputDir = vm["output-dir"].as<std::string>();
  }
  return cfg;
}

// Read the random numbers config.
ActsExamples::RandomNumbers::Config
ActsExamples::Options::readRandomNumbersConfig(
    const boost::program_options::variables_map& vm) {
  ActsExamples::RandomNumbers::Config cfg;
  cfg.seed = vm["rnd-seed"].as<uint64_t>();
  return cfg;
}

*/