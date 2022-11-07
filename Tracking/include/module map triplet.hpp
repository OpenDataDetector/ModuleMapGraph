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

#ifndef __module_triplet_hpp
#include "module triplet.hpp"
#endif

using namespace std;

//=======================================
class module_map_triplet : public TObject
//=======================================
{
  private:
    map <vector<int long>, module_triplet > m_ModMap;

  public:
    module_map_triplet () {}
    ~module_map_triplet () {}

    friend bool operator == (const module_map_triplet&, const module_map_triplet&);
    friend bool operator != (const module_map_triplet&, const module_map_triplet&);

    void save_TTree (string);
    void read_TTree (string);
};

#endif