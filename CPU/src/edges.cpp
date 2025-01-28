/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2025 COLLARD Christophe
 * copyright © 2025 Centre National de la Recherche Scientifique
 * copyright © 2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "edges.hpp"

//---------------------
template <class T>
edges<T>::edges (int n)
//---------------------
{
  int _nb_edges = n;
  _edge_source = std::vector<int> (_nb_edges);
  _edge_target = std::vector<int> (_nb_edges);
  //std::vector<int> _ACORN_edge_source, _ACORN_edge_target;
  //  bool _ACORN;
  _dR = std::vector<T> (_nb_edges);
  _dz = std::vector<T> (_nb_edges);
  _deta = std::vector<T> (_nb_edges);
  _dphi = std::vector<T> (_nb_edges);
  _phi_slope = std::vector<T> (_nb_edges);
  _r_phi_slope = std::vector<T> (_nb_edges);
}
