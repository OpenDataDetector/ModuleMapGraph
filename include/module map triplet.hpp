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

#ifndef __module_map_triplet_hpp
#define __module_map_triplet_hpp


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

#ifndef __hits
#include <hits>
#endif

#ifndef __TTree_hits
#include <TTree hits>
#endif

#ifndef __TTree_particles
#include <TTree particles>
#endif

#ifndef __hits_infos
#include <hits infos>
#endif

#ifndef __geometric_cuts
#include <geometric cuts>
#endif

#ifndef __module_triplet
#include <module triplet>
#endif

#ifndef __module_map_triplet
#include <module map triplet>
#endif

#ifndef __edge
#include <edge>
#endif

#ifndef __iterator
#include <iterator>
#endif

//===================================================================
template <class T, class U> class module_map_triplet : public TObject
//===================================================================
{
  private:
    // event nb / modules triplet nb (ex: 1,2,3) / module_triplet
    // std::multimap <std::pair<int, std::vector<uint64_t>, module_triplet<T,U>> _ModMap;
    TTree_particles<T> _ModMap_particles;
    std::multimap <std::vector<uint64_t>, module_triplet<T,U>> _ModMap;
    std::multimap <std::vector<uint64_t>, std::vector<int>> _module_particles;
    std::multimap <std::vector<uint64_t>, geometric_cuts<T>> _module12_GeometricCuts;
    std::multimap <std::vector<uint64_t>, geometric_cuts<T>> _module23_GeometricCuts;

//    pair <const vector<unsigned long long>, module_triplet<T>> pr;
    std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<T,U>>> p;

  public:
    module_map_triplet () {} //p = new _Rb_tree_iterator <pair <const vector<long long unsigned int>, module_triplet<float> > >;}
    module_map_triplet (boost::program_options::variables_map&, const std::string&, const std::string&);
    ~module_map_triplet () {} //delete p;}

    bool operator ! () {return !_ModMap.size();}
//    bool operator += (const module_triplet<T>);
    template <class Tf, class Uf> friend bool operator == (const module_map_triplet<Tf,Uf>&, const module_map_triplet<Tf,Uf>&);
    template <class Tf, class Uf> friend bool operator != (const module_map_triplet<Tf,Uf>&, const module_map_triplet<Tf,Uf>&);
    inline std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<T,U>>> begin() {return _ModMap.begin();}
    inline std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<T,U>>> end() {return _ModMap.end();}
    int size () {return _ModMap.size();}
//    void begin () {p = _ModMap.begin();}

    module_map_triplet<T,U>& operator ++ (int) {p++; return *this;}
    const std::vector<uint64_t>* first () {return &p->first;}
    std::pair <const std::vector <uint64_t>, module_triplet<T,U>>* get () {return &(*p);}
    const std::map <std::vector <uint64_t>, module_triplet<T,U>>* operator () () const {return &_ModMap;}
    const std::map <std::vector<uint64_t> , module_triplet<T,U> >& Map () const {return _ModMap;}
    bool add_triplet_occurence (const int&, const int&, const int&, const geometric_cuts<T>&, const geometric_cuts<T>&, const particle<T>&, const U&, const U&);
    bool add_triplet_occurence (const std::vector<uint64_t>&, const TTree_hits<T>&, const TTree_particles<T>&, const geometric_cuts<T>&);

    void save_TTree (std::string);
    void read_TTree (std::string);
};

#endif
