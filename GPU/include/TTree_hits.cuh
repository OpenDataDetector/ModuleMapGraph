/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type TTree hits
#endif

#include <colors>
#include <parameters>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <utility>
#include <set>
//#include <algorithm>
//#include <execution>
#include <vector>
#include <TFile.h>
#include <TTree.h>
#include <boost/type_index.hpp>
#include <TTree_hits>
#include <CUDA_module_map_doublet>
//#include <hits>


//======================================
template <class T> class CUDA_TTree_hits
//======================================
{
//  friend hits;
  private:
    //---------
    // CPU data
    //---------
    int _size;
    mutable int _position;
    bool _true_graph;
    bool _extra_features;

    int _nb_modules;
    std::vector<int> _hits_modules_map;

    // particles properties for std root files compatibility only
    int* module_SP; // module # on which SP is
    std::vector<uint64_t> _hit_id;
    std::vector<T> _x, _y, _z;
    std::vector<T> _R, _eta, _phi;
    std::vector<int> _hit_indice; // indices for pts: _indice_first+1 -> indice_last
    std::vector<int> _vertices;

    //---------
    // GPU data
    //---------
    T *_cuda_x, *_cuda_y, *_cuda_z;
    T *_cuda_R, *_cuda_eta, *_cuda_phi;
    int *_cuda_hit_indice, *_cuda_vertices;

    void allocate_memory();

  public:
//    CUDA_TTree_hits () {}
    CUDA_TTree_hits (TTree_hits<T>&, const std::multimap<uint64_t,int>&);
//    TTree_hits (hits<T>&);  // cast conversion to hits
    ~CUDA_TTree_hits ();

//    inline void build_R () {std::transform (std::execution::par_unseq, std::begin(_x), std::end(_x), std::begin(_y), std::begin(_R), [](data_type2 xi, data_type2 yi) {return sqrt (xi * xi + yi * yi);});}


    inline int size () {return _size;}
    void get (int) const;
    inline uint64_t hit_id (int i) {return _hit_id[i];}
    inline uint64_t R (int i) {return _R[i];}
    inline const uint64_t& hit_id () const {return _hit_id[_position];}
    inline const T x () const {return _x[_position];}
    inline const T y () const {return _y[_position];}
    inline const T z () const {return _z[_position];}
    inline T R () const {return _R[_position];}
    inline T eta () const {return _eta[_position];}
    inline T phi () const {return _phi[_position];}
    inline std::vector<int>& vertices () {return _vertices;}
    void DeviceToHost ();

    void HostToDevice();
    inline T* cuda_x () {return _cuda_x;}
    inline T* cuda_y () {return _cuda_y;}
    inline T* cuda_z () {return _cuda_z;}
    inline T* cuda_R () {return _cuda_R;}
    inline T* cuda_eta () {return _cuda_eta;}
    inline T* cuda_phi () {return _cuda_phi;}
    inline int* cuda_hit_indice () {return _cuda_hit_indice;}
    inline int* cuda_vertices () {return _cuda_vertices;}
};
