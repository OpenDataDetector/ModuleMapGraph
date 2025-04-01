/***********************************************************************
 * Module Map Graph library
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * Laboratoire des 2 Infinis de Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA tracks
#endif

//#include <CUDA_mask>
//#include <CUDA_stream_compaction>
#include <CUDA_edges>

//=================================
class CUDA_tracks
//=================================
{
  private:
    int _max_hits_per_track;
    int _max_tracks;
    int *_nb_hits;
    int *_hits;

  public:
    CUDA_tracks (int, int);
    ~CUDA_tracks ();

    template <class T> void add (CUDA_edges<T>&, int);
    template <class T> void reverse_add (CUDA_edges<T>&, int);
    void save (int, std::string&);
};
