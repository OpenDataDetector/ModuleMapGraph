/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA edges
#endif

#include <CUDA_mask>
#include <CUDA_stream_compaction>

//=================================
template <class T> class CUDA_edges
//=================================
{
  private:
    int _nb_edges;
    int *_edge_source, *_edge_target;
    T *_edge_weight;

  public:
    CUDA_edges () {_nb_edges = 0;}
    CUDA_edges (int);
    CUDA_edges (CUDA_edges<T>*, CUDA_mask&, int);
    ~CUDA_edges ();

    void build (CUDA_edges<T>*, CUDA_mask&, int);
    void reduce (CUDA_mask&, int);
    inline int size () {return _nb_edges;}
    inline int* source () {return _edge_source;}
    inline int* target () {return _edge_target;}
    inline T* weight () {return _edge_weight;}
    inline void set_source (int* source) {_edge_source = source;}
    inline void set_target (int* target) {_edge_target = target;}
//    void compact (CUDA_edges<T>&, CUDA_mask&);
};
