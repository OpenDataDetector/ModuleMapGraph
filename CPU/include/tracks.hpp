/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2025 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type tracks
#endif

#include <boost/program_options.hpp>
#include <parameters>
#include <colors>
#include <hit>

//=============================
template <class T> class tracks
//=============================
{
  private:
    std::string _events_dir, _output_dir;
    int _nb_events;
    std::multimap<uint64_t, std::vector<int>> _particleID_EdgeIndices; // edge -> src / dest indices
    std::multimap<int, hit<T>> _indice_hit; // hit indice - hit features

  public:
    tracks (boost::program_options::variables_map&);
    void read_csv (const std::string&, const std::string&);
};
