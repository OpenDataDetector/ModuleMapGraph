/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __common_options_hpp
#define __common_options_hpp

#ifndef __string
#include <string>
#endif

#ifndef __iostream
#include <iostream>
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

enum class output_format : uint8_t {
  DirectoryOnly = 0,
  Root = 1,
  Csv = 2,
  Obj = 4,
  Json = 8,
  Txt = 16,
  All = std::numeric_limits<uint8_t>::max()
};

//==================
class common_options
//==================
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

    /// Add common graph-related options.
    template <class T> void add_graph_options (boost::program_options::options_description&);

    /// Parse options and return the resulting variables map.
    ///
    /// Automatically prints the help text if requested.
    ///
    /// @returns Empty variables map if help text was shown.
    boost::program_options::variables_map parse (const boost::program_options::options_description&, int, char**) noexcept(false);
    /// Read the log level.
//    Acts::Logging::Level read_log_level (const boost::program_options::variables_map&);
    /// Read the sequencer config.
//    ActsExamples::Sequencer::Config read_sequencer_config (const boost::program_options::variables_map&);
};


#endif