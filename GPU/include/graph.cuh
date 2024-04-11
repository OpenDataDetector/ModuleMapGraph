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
#include <boost/regex.hpp>

//=================================
template <class T> class CUDA_graph
//=================================
{
  private:
    int _size;
    int *_ivertex, *_overtex, *_sorted_overtex;

  public:
    CUDA_graph (const std::string&, const std::string&);
    ~CUDA_graph ();
};
