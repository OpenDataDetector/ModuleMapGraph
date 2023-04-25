/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type module map triplet
#endif

#ifndef __module_map_creator_hpp
#define __module_map_creator_hpp


#ifndef __time_h
#include <time.h>
#endif

#ifndef __string
#include <string>
#endif

#ifndef __iostream
#include <iostream>
#endif

#ifndef __filesystem
#include <filesystem>
#endif

#ifndef __map
#include <map>
#endif

#ifndef __TFile_h
#include <TFile.h>
#endif

#ifndef __TTree_h
#include <TTree.h>
#endif

#ifndef __boost_program_options_hpp
#include <boost/program_options.hpp>
#endif

#ifndef __boost_graph_adjacency_list_hpp
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef __boost_regex_hpp
#include <boost/regex.hpp>
#endif

//#ifndef __dynamic_property_map_hpp
//#include <boost/property_map/dynamic_property_map.hpp>
//#endif

#ifndef __hits
#include <hits>
#endif

#ifndef __TTree_hits
#include <TTree hits>
#endif

#ifndef __TTree_hit
#include <TTree hit>
#endif

#ifndef __TTree_particles
#include <TTree particles>
#endif

#ifndef __hits_infos
#include <hits infos>
#endif

#ifndef __module_map_triplet
#include <module map triplet>
#endif


//===================================================================
template <class T, class U> class module_map_creator : public TObject
//===================================================================
{
  private:
    std::string _event_id;
    std::string _input_dir, _output_dir, _module_map_dir;
    bool not_follow_electrons;
//    bool true_graph, save_graph;
    T _min_pt;
    long unsigned int _min_N_hits;
//    bool _phi_slice;
//    T _phi_slice_cut1;
//    T _phi_slice_cut2;
//    bool _eta_region;
//    T _eta_cut1;
//    T _eta_cut2;

    module_map_triplet<T,U> _module_map_triplet;

  public:
    module_map_creator () {} //p = new _Rb_tree_iterator <pair <const vector<long long unsigned int>, module_triplet<float> > >;}
    module_map_creator (boost::program_options::variables_map&);
    ~module_map_creator () {} //delete p;}

    void build (std::string, std::string);
};

#endif
