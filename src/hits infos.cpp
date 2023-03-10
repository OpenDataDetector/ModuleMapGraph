/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_SRC__HITS_INFOS_CPP_
#define TRACKING_SRC__HITS_INFOS_CPP_

#include "hits infos.hpp"

//---------------------------------------------------------------------------------
template <class T>
hits_infos<T>::hits_infos (TTree_hits<T>& TTh, TTree_particles<T>& TTp)
//---------------------------------------------------------------------------------
{ assert (TTh.size() && TTp.size());

  hits = &TTh;
  particles = &TTp;
  for (int i=0; i<TTh.size(); i++)
    { TTh.get(i);
      r.push_back(TTh.R()); //R(TTh.x(), TTh.y()); // sqrt (TTh.x() * TTh.x() + TTh.y() * TTh.y());
    }
}


#endif


