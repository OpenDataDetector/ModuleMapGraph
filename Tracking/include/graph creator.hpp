#ifndef __cplusplus
#error Must use C++ for the type vector
#endif

#ifndef __graph_creator_hpp
#define __graph_creator_hpp


#ifndef __string
#include <string>
#endif

#ifndef __iostream
#include <iostream>
#endif

#ifndef __TFile_h
#include <TFile.h>
#endif

#ifndef __TTree_h
//#include <TTree.h>
#endif

#ifndef __boost_program_options_hpp
#include <boost/program_options.hpp>
#endif

#ifndef __adjacency_list_hpp
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef __module_map_triplet
#include <module map triplet>
#endif

//#include "Acts/Utilities/Logger.hpp"
// #include "ModuleMapCreatorWriter.hpp"
// #include "GraphCreatorWriter.hpp"
// #include "ActsExamples/Utilities/OptionsFwd.hpp"

/// Add GraphCreation options.
///
/// @param desc The options description to add options to

// cf GraphCreationUtil.hpp

// class vertex ?
    struct VertexProperty {
        float r;
        float phi;
        float z;
        int hit_id;
    };

// clss edge ?
    struct EdgeProperty { 
        float dEta;
        float dPhi;
        float dr;
        float dz;
    };

using graph = boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, VertexProperty, EdgeProperty>;
    typedef boost::graph_traits<graph>::vertex_descriptor vertex;
    typedef boost::graph_traits<graph>::edge_descriptor edge;

    struct VertexPropertyTrue {
        float r;
        float phi;
        float z;
        int hit_id;
        float pt_particle;
        float eta;
        //int index; //not set yet
    };

    struct EdgePropertyTrue { 
        int is_segment_true;
        float pt_particle;
        int mask_edge;
        int region;
    };
    using graph_true = boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, VertexPropertyTrue,EdgePropertyTrue>;
    typedef boost::graph_traits<graph_true>::edge_descriptor edge_true; 

using namespace std;

//====================================
template <class T> class graph_creator
//====================================
{
  private:
    string input_dir, output_dir, module_map_dir;
    bool true_graph, save_graph;
    T min_pt;
    long unsigned int min_N_hits;
    bool phi_slice;
    T phi_slice_cut1;
    T phi_slice_cut2;
    bool eta_region;
    T eta_cut1;
    T eta_cut2;

    TFile* m_mmFile;
    module_map_triplet<T> m_modMap; // pointer ??????


  public:
    graph_creator (boost::program_options::variables_map&);
    ~graph_creator () {}
};


#endif