#ifndef __cplusplus
#error Must use C++ for the type vector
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

#ifndef __TFile_h
#include <TFile.h>
#endif

#ifndef __TTree_h
#include <TTree.h>
#endif

#ifndef __module_triplet
#include <module triplet>
#endif

using namespace std;

//==========================================================
template <class T> class module_map_triplet : public TObject
//==========================================================
{
  private:
    map <vector<unsigned long long>, module_triplet<T> > m_ModMap;

  public:
    module_map_triplet () {}
    ~module_map_triplet () {}

    bool operator ! () {return !m_ModMap.size();}
    template <class Tf> friend bool operator == (const module_map_triplet<Tf>&, const module_map_triplet<Tf>&);
    template <class Tf> friend bool operator != (const module_map_triplet<Tf>&, const module_map_triplet<Tf>&);

    const map <vector <unsigned long long>, module_triplet<T>>& operator () () const {return m_ModMap;}

    void save_TTree (string);
    void read_TTree (string);
};

#endif