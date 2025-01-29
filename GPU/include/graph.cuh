/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA graph
#endif

#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <boost/regex.hpp>
#include <colors>
#include <CUDA_edges>

//=================================
template <class T> class CUDA_graph
//=================================
{
  private:
    int _vertices_size, _edges_size;
    int *_vertex;
    int *_sorted_overtex;
    CUDA_edges<T> *_edges;
    clock_t _start, _end;

  public:

    CUDA_graph (const std::string&, const std::string&, const std::string&);
    ~CUDA_graph ();

    __device__ inline int* ivertex () {return (*_edges).source();}
    __device__ inline int* overtex () {return (*_edges).target();}

    inline CUDA_edges<T>* edges () const {return _edges;}
    inline int vertices () const {return _vertices_size;}
    inline int size () const {return (*_edges).nb_edges();}
    inline int* vertices_in () const {return (*_edges).source();}
    inline int* vertices_out () const {return (*_edges).target();}
    inline T* weights () const {return (*_edges).weight();}
    inline int* hit_id () const {return _vertex;}
};
