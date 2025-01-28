/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2025 COLLARD Christophe
 * copyright © 2025 Centre National de la Recherche Scientifique
 * copyright © 2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "nodes.hpp"

//---------------------
template <class T>
nodes<T>::nodes (int n)
//---------------------
{
  _nb_nodes = n;
  _hit_id = std::vector<uint64_t> (_nb_nodes);
  _R = std::vector<T> (_nb_nodes);
  _z = std::vector<T> (_nb_nodes);
  _eta = std::vector<T> (_nb_nodes);
  _phi = std::vector<T> (_nb_nodes);
  _ACORN_positions = std::vector<int> (_nb_nodes);;
}
