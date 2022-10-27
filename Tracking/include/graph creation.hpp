#ifndef __graph_creation_options_hpp
#define __graph_creation_options_hpp

#ifndef __string
#include <string>
#endif

#ifndef __boost_program_options_hpp
#include <boost/program_options.hpp>
#endif

//#include "Acts/Utilities/Logger.hpp"
// #include "ModuleMapCreatorWriter.hpp"
// #include "GraphCreatorWriter.hpp"
// #include "ActsExamples/Utilities/OptionsFwd.hpp"

/// Add GraphCreation options.
///
/// @param desc The options description to add options to

using namespace std;

class graph_creation
{
  public:
    graph_creation () {}
    ~graph_creation () {}

    void add_options (boost::program_options::options_description&);
};


/// Read GraphCreation options to create the algorithm config.
///
/// @param variables The variables to read from
/*
ModuleMapCreatorWriter::Config readModuleMapWriterConfig(
    const Variables& variables);

GraphCreatorWriter::Config readGraphCreatorConfig(
    const Variables& variables);
*/

#endif