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

      _x_v = TTh.x();
      _y_v = TTh.y();
      _z_v = TTh.z();
//      int p = -1;
//      std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> particles_range = TTp.equal_range (TTh.particle_ID());
      int p = TTp.find_particle (TTh.particle_ID());
      if (p>=0)
        { TTp.get(p);
          _x_v -= TTp.vx();
          _y_v -= TTp.vy();
          _z_v -= TTp.vz();
        }
      particle.push_back (p);

//      PID_hitsinfo.insert (TTh.particle_ID(), i);
//      hitID_hitsinfo.insert (TTh.hit_id(), i);
    }
}


#endif


