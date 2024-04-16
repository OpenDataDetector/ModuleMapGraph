/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA walk through
#endif

#include <string>
#include <iostream>
#include <boost/regex.hpp>
#include <CUDA_graph>

//=======================================
template <class T> class CUDA_walkthrough
//=======================================
{
  private:
    int _size;
    std::string _events_dir, _output_dir;
    int* _first_vertex;
    int* _edge_range;

    void read_event (const std::string&);
    void cudaFree ();

  public:
    CUDA_walkthrough (boost::program_options::variables_map&);
    ~CUDA_walkthrough () {}

    void incoming_vertex (const CUDA_graph<T>&);
};
