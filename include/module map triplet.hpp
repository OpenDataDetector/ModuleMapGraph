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

#ifndef __graph_creation_options_hpp
#define __graph_creation_options_hpp


#ifndef __time_h
#include <time.h>
#endif

#ifndef __string
#include <string>
#endif

#ifndef __iostream
#include <iostream>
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

#ifndef __module_triplet
#include <module triplet>
#endif

#include <iterator>

//===================================================================
template <class T, class U> class module_map_triplet : public TObject
//===================================================================
{
  private:
    std::multimap <std::vector<uint64_t>, module_triplet<T,U>> m_ModMap;
//    pair <const vector<unsigned long long>, module_triplet<T>> pr;
    std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<T,U>>> p;

  public:
    module_map_triplet () {} //p = new _Rb_tree_iterator <pair <const vector<long long unsigned int>, module_triplet<float> > >;}
    ~module_map_triplet () {} //delete p;}

    bool operator ! () {return !m_ModMap.size();}
//    bool operator += (const module_triplet<T>);
    template <class Tf, class Uf> friend bool operator == (const module_map_triplet<Tf,Uf>&, const module_map_triplet<Tf,Uf>&);
    template <class Tf, class Uf> friend bool operator != (const module_map_triplet<Tf,Uf>&, const module_map_triplet<Tf,Uf>&);
    inline std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<T,U>>> begin() {return m_ModMap.begin();}
    inline std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<T,U>>> end() {return m_ModMap.end();}
    int size () {return m_ModMap.size();}
//    void begin () {p = m_ModMap.begin();}

    module_map_triplet<T,U>& operator ++ (int) {p++; return *this;}
    const std::vector<uint64_t>* first () {return &p->first;}
    std::pair <const std::vector <uint64_t>, module_triplet<T,U>>* get () {return &(*p);}
    const std::map <std::vector <uint64_t>, module_triplet<T,U>>* operator () () const {return &m_ModMap;}
    const std::map <std::vector<uint64_t> , module_triplet<T,U> >& Map () const {return m_ModMap;}

    void save_TTree (std::string);
    void read_TTree (std::string);
};

#endif
