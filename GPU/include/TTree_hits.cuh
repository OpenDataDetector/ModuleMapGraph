/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2024,2025 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA TTree hits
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
#include <CUDA_vector_tools>
#include <TTree_hits>
#include <CUDA_module_map_doublet>
#include <hit>
#include <hits>
#include <CUDA_hits>


//=============================================================
template <class T> class CUDA_TTree_hits : public TTree_hits<T> //, CUDA_hits<T>
//=============================================================
{
  using TTree_hits<T>::_size;
  using TTree_hits<T>::_x, TTree_hits<T>::_y, TTree_hits<T>::_z;
//  using TTree_hits<T>::_true_graph, TTree_hits<T>::_extra_features;
  using TTree_hits<T>::_hit_id;
  using TTree_hits<T>::_R, TTree_hits<T>::_eta, TTree_hits<T>::_phi;
//  using TTree_hits<T>::_moduleID_TTreeHits_map;

  private:
    //---------
    // CPU data
    //---------
    std::string _event_ID;
    std::vector<int> _hit_indice; // indices for pts: _indice_first+1 -> indice_last
//    std::vector<T> _R, _eta, _phi;

    //---------
    // GPU data
    //---------
    bool _gpu_mem_allocated;
//    using CUDA_hits<T>::_size;
//    using CUDA_hits<T>::_cuda_x, CUDA_hits<T>::_cuda_y, CUDA_hits<T>::_cuda_z;
    T *_cuda_x, *_cuda_y, *_cuda_z;
    T *_cuda_R, *_cuda_eta, *_cuda_phi;
    uint64_t *_cuda_hit_id;
    int *_cuda_hit_indice;
    bool *_cuda_vertices;

  public:
    CUDA_TTree_hits ();
    CUDA_TTree_hits (bool true_graph, bool extra_features): TTree_hits<T> (true_graph, extra_features) {_gpu_mem_allocated = false;}
    CUDA_TTree_hits (TTree_hits<T>&, const std::multimap<uint64_t,int>&);
//    TTree_hits (hits<T>&);  // cast conversion to hits
    ~CUDA_TTree_hits ();

//    inline void build_R () {std::transform (std::execution::par_unseq, std::begin(_x), std::end(_x), std::begin(_y), std::begin(_R), [](data_type2 xi, data_type2 yi) {return sqrt (xi * xi + yi * yi);});}

    inline int size() {return _size;}
    void initialize (const std::multimap<uint64_t,int>&);
    void add_event (std::string&, TTree_hits<T>&, const std::multimap<uint64_t,int>&);
//    void decorations ();
    inline std::string event_id () {return _event_ID;} // change value [0] if multiple id
    inline T R (int i) {return _R[i];}
    inline T eta (int i) const {return _eta[i];}
    inline T phi (int i) const {return _phi[i];}

    void DeviceToHost ();
    void HostToDevice ();
    void cuda_free();
    inline uint64_t* cuda_hit_id () {return _cuda_hit_id;}
    inline T* cuda_x () {return _cuda_x;}
    inline T* cuda_y () {return _cuda_y;}
    inline T* cuda_z () {return _cuda_z;}
    inline T* cuda_R () {return _cuda_R;}
    inline T* cuda_eta () {return _cuda_eta;}
    inline T* cuda_phi () {return _cuda_phi;}
    inline int* cuda_hit_indice () {return _cuda_hit_indice;}
    inline bool* cuda_vertices () {return _cuda_vertices;}
};
