/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA nodes
#endif

#include <string>
#include <iostream>
#include <nodes>
#include <CUDA_TTree_hits>
#include <CUDA_prescan>
#include <CUDA_stream_compaction>

//=================================
template <class T> class CUDA_nodes
//=================================
{
  private:
    int _nb_nodes;
//    T *_cuda_x, *_cuda_y, *_cuda_z;
    uint64_t *_cuda_hit_id;
    T *_cuda_R, *_cuda_z, *_cuda_eta, *_cuda_phi;
    int *_cuda_ACORN_positions;

  public:
    CUDA_nodes() {_nb_nodes = 0;}
    ~CUDA_nodes ();

    inline int nb_nodes () {return _nb_nodes;}
    void reduce (CUDA_TTree_hits<T>&, int*, int, int);
    void reduce (CUDA_hits<T>&, int*, int, int);
    void kill ();
    inline uint64_t* cuda_hitID () {return _cuda_hit_id;}
    inline T* cuda_R () {return _cuda_R;}
    inline T* cuda_z () {return _cuda_z;}
    inline T* cuda_eta () {return _cuda_eta;}
    inline T* cuda_phi () {return _cuda_phi;}
    inline int* cuda_ACORN_positions () {return _cuda_ACORN_positions;}
    void DeviceToHost (nodes<T>&);
};
