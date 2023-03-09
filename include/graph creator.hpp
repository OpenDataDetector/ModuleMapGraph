/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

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

#ifndef __filesystem
#include <filesystem>
#endif

#ifndef __boost_program_options_hpp
#include <boost/program_options.hpp>
#endif

#ifndef __boost_refex_hpp
#include <boost/regex.hpp>
#endif

#ifndef __boost_graph_adjacency_list_hpp
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef __module_map_triplet
#include <module map triplet>
#endif

#ifndef __hits
#include <hits>
#endif

#ifndef __TTree_hits
#include <TTree hits>
#endif

#ifndef __particles
#include <particles>
#endif

#ifndef __TTree_particles
#include <TTree particles>
#endif

#ifndef __hits_infos
#include <hits infos>
#endif

#ifndef __graph
#include <graph>
#endif

#ifndef __graph_true
#include <graph true>
#endif

//#include "Acts/Utilities/Logger.hpp"
// #include "ModuleMapCreatorWriter.hpp"
// #include "GraphCreatorWriter.hpp"
// #include "ActsExamples/Utilities/OptionsFwd.hpp"

/// Add GraphCreation options.
///
/// @param desc The options description to add options to

// cf GraphCreationUtil.hpp

//typedef boost::graph_traits<graphdef>::vertex_descriptor vertex;
//typedef boost::graph_traits<graphdef>::edge_descriptor edge;
typedef boost::unordered_map<uint64_t,int> mapB;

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

        struct m_Links{
        float z0;
        float dy;
        float dx;
        hit<float> hitInfo;
//        int hit_id;
//        float x;
//        float y;
//        float z;
//      edge<T>* edgeInfo;
        float deta;
        float dphi;
        float dr;
        float dz;
        };

//    using graph_true = boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, VertexPropertyTrue,EdgePropertyTrue>;
//    typedef boost::graph_traits<graph_true>::edge_descriptor edge_true_type;

//====================================
template <class T> class graph_creator
//====================================
{
  private:
    std::string event_id;
    std::string input_dir, output_dir, module_map_dir;
    bool true_graph, save_graph;
    T min_pt;
    long unsigned int min_N_hits;
    bool _phi_slice;
    T _phi_slice_cut1;
    T _phi_slice_cut2;
    bool _eta_region;
    T _eta_cut1;
    T _eta_cut2;

    module_map_triplet<T> m_modMapTriplet; // pointer ??????


  public:
    graph_creator (boost::program_options::variables_map&);
    ~graph_creator () {}

    void build (std::string, std::string);
};


#endif