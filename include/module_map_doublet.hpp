/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2023 COLLARD Christophe
 * copyright © 2023 Centre National de la Recherche Scientifique
 * copyright © 2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type module map doublet
#endif

#include <time.h>
#include <string>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <map>
#include <TFile.h>
#include <TTree.h>
#include <boost/program_options.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/regex.hpp>
#include <colors>
#include <hits>
#include <TTree_hits>
#include <TTree_particles>
#include <hits_infos>
#include <geometric_cuts>
#include <module_triplet>
#include <edge>
#include <iterator>

//==========================================================
template <class T> class module_map_doublet : public TObject
//==========================================================
{
  private:
    bool _strip_hit_pair;
    std::multimap <std::vector<uint64_t>, module_doublet<T>> _ModMapDoublet;

    void add_event_doublets (const std::string&, const std::string&, const std::string&, const T&);


  public:
    module_map_doublet () {} //p = new _Rb_tree_iterator <pair <const vector<long long unsigned int>, module_triplet<float> > >;}
    module_map_doublet (boost::program_options::variables_map&, const std::string&, const std::string&);
    ~module_map_doublet () {} //delete p;}

    inline bool operator ! () {return !_ModMapDoublet.size();}
    template <class Tf> friend bool operator == (const module_map_doublet<Tf>&, const module_map_doublet<Tf>&);
    template <class Tf> friend bool operator != (const module_map_doublet<Tf>&, const module_map_doublet<Tf>&);
    inline int size () const {return _ModMapDoublet.size();}

    void add_doublet_occurence (const std::vector<uint64_t>&, const TTree_hits<T>&, const TTree_particles<T>&, const geometric_cuts<T>&);
};
