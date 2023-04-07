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

#include <iterator>

using namespace std;

//==========================================================
template <class T> class module_map_triplet : public TObject
//==========================================================
{
  private:
    map <vector<unsigned long long>, module_triplet<T>> m_ModMap;
//    pair <const vector<unsigned long long>, module_triplet<T>> pr;
    _Rb_tree_iterator <pair <const vector<long long unsigned int>, module_triplet<T>>> p;

  public:
    module_map_triplet () {} //p = new _Rb_tree_iterator <pair <const vector<long long unsigned int>, module_triplet<float> > >;}
    ~module_map_triplet () {} //delete p;}

    bool operator ! () {return !m_ModMap.size();}
    template <class Tf> friend bool operator == (const module_map_triplet<Tf>&, const module_map_triplet<Tf>&);
    template <class Tf> friend bool operator != (const module_map_triplet<Tf>&, const module_map_triplet<Tf>&);

    int size () {return m_ModMap.size();}
    void begin () {p = m_ModMap.begin(); cout << "first element = " << (p)->first[2] << endl; cout << "first element = " << (++p)->first[2] << endl;}// (p)->first[0] = 10; cout << m_ModMap.begin()->first[0] << endl;}
    const map <vector <unsigned long long>, module_triplet<T>>& operator () () const {return m_ModMap;}

    void save_TTree (string);
    void read_TTree (string);
};

#endif