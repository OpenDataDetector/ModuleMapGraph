// This file is part of the Acts project.
//
// Copyright (C) 2017-2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#pragma once

#ifndef __common_options_hpp
#define __common_options_hpp

#include "Acts/Utilities/EnumBitwiseOperators.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsExamples/Framework/RandomNumbers.hpp"
#include "ActsExamples/Framework/Sequencer.hpp"

#ifndef __string
#include <string>
#endif

#ifndef __fstream
#include <fstream>
#endif

#ifndef __exception
#include <exception>
#endif

#ifndef __regex
#include <regex>
#endif

#ifndef __system_error
#include <system_error>
#endif

#ifndef __boost_program_options_hpp
#include <boost/program_options.hpp>
#endif

using namespace boost::program_options;
using namespace std;


enum class output_format : uint8_t {
  DirectoryOnly = 0,
  Root = 1,
  Csv = 2,
  Obj = 4,
  Json = 8,
  Txt = 16,
  All = std::numeric_limits<uint8_t>::max()
};

class common_options
{
  public:
    common_options (boost::program_options::options_description&);
    ~common_options () {}

    /// Add sequencer options, e.g. number of events.
    void add_sequencer_options (boost::program_options::options_description&);
    /// Add common input-related options.
    void add_input_options (boost::program_options::options_description&);
    void add_output_options (boost::program_options::options_description&, const output_format&);
    /// Add random number options such as the global seed.
    void add_random_numbers_options (boost::program_options::options_description&);
    /// Add common geometry-related options.
    void add_geometry_options (boost::program_options::options_description&);
    /// Add common material-related options.
    void add_material_options (boost::program_options::options_description&);

    /// Parse options and return the resulting variables map.
    ///
    /// Automatically prints the help text if requested.
    ///
    /// @returns Empty variables map if help text was shown.
    boost::program_options::variables_map parse (const boost::program_options::options_description&, int, char**) noexcept(false);
    /// Read the log level.
    Acts::Logging::Level read_log_level (const boost::program_options::variables_map&);
    /// Read the sequencer config.
    ActsExamples::Sequencer::Config read_sequencer_config (const boost::program_options::variables_map&);
};

namespace ActsExamples {

enum class OutputFormat : uint8_t {
  DirectoryOnly = 0,
  Root = 1,
  Csv = 2,
  Obj = 4,
  Json = 8,
  Txt = 16,
  All = std::numeric_limits<uint8_t>::max()
};

ACTS_DEFINE_ENUM_BITWISE_OPERATORS(OutputFormat)

namespace Options {


/// Construct the options description with minimal default options.
///
/// @param caption Optional help text caption


/// Add common output-related options.
void addOutputOptions(boost::program_options::options_description& opt,
                      OutputFormat format);

/// Parse options and return the resulting variables map.
///
/// Automatically prints the help text if requested.
///
/// @returns Empty variables map if help text was shown.
boost::program_options::variables_map parse(
    const boost::program_options::options_description& opt, int argc,
    char* argv[]);

/// Read the log level.
Acts::Logging::Level readLogLevel(
    const boost::program_options::variables_map& vm);

/// Read the sequencer config.
Sequencer::Config readSequencerConfig(
    const boost::program_options::variables_map& vm);

// Read the random numbers config.
RandomNumbers::Config readRandomNumbersConfig(
    const boost::program_options::variables_map& vm);

}  // namespace Options
}  // namespace ActsExamples

#endif