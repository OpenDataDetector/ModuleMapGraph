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
#include <module_doublet>
#include <module_triplet>
#include <edge>
#include <iterator>

//===================================================================
template <class T, class U> class module_map_triplet : public TObject
//===================================================================
{
  private:
    bool _strip_hit_pair;
    // event nb / modules triplet nb (ex: 1,2,3) / module_triplet
    // std::multimap <std::pair<int, std::vector<uint64_t>, module_triplet<T,U>> _ModMap;
//    module_map_doublet<T> _module_map_doublet;
    TTree_particles<T> _ModMap_particles;
    std::vector<geometric_cuts<T>> _cuts12, _cuts23;
    std::vector<T> _diff_dzdr, _diff_dydx;

    std::multimap <std::vector<uint64_t>, module_triplet<U>> _ModMap;
    std::multimap <std::vector<uint64_t>, module_doublet<T>> _module_map_doublet;
    std::multimap <std::vector<uint64_t>, module_triplet<U>> _module_map_triplet;

//    std::multimap <std::vector<uint64_t>, module_doublet<T>> _ModMapDoublet;
//    std::multimap <std::vector<uint64_t>, std::vector<int>> _map_ModuleTriplet_ModuleDoublets;
///    std::multimap <std::vector<uint64_t>, std::vector<int>> _moduleID_particles;
    std::multimap <std::vector<uint64_t>, std::vector<T>> _modules_particlesKey;
    std::multimap <std::vector<T>, int> _particlesSPECS_TTp_link;
    void add_event_triplets (const std::string&, const std::string&, const std::string&, const T&);


  public:
    module_map_triplet () {} //p = new _Rb_tree_iterator <pair <const vector<long long unsigned int>, module_triplet<float> > >;}
    module_map_triplet (boost::program_options::variables_map&, const std::string&, const std::string&);
    ~module_map_triplet () {} //delete p;}

    inline bool operator ! () {return !_ModMap.size();}
//    bool operator += (const module_triplet<T>);
    template <class Tf, class Uf> friend bool operator == (const module_map_triplet<Tf,Uf>&, const module_map_triplet<Tf,Uf>&);
    template <class Tf, class Uf> friend bool operator != (const module_map_triplet<Tf,Uf>&, const module_map_triplet<Tf,Uf>&);
    inline std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<U>>> begin() {return _ModMap.begin();}
    inline std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<U>>> end() {return _ModMap.end();}
    inline int size () const {return _ModMap.size();}

    const std::multimap <std::vector <uint64_t>, module_triplet<U>>* operator () () const {return &_ModMap;}
    const std::multimap <std::vector<uint64_t> , module_triplet<U> >& Map () const {return _ModMap;}
    std::multimap <std::vector<uint64_t> , module_triplet<U> >& Map () {return _ModMap;}
    bool add_triplet_occurence (const std::vector<uint64_t>&, const TTree_hits<T>&, const TTree_particles<T>&, const geometric_cuts<T>&, const geometric_cuts<T>&, const T&, const T&);
    void merge (const module_map_triplet<T,U>&);

    void save_txt (std::string);
    void save_TTree (std::string);
    void read_TTree (std::string);
//    void save (std::string);
    void read (std::string);
};
