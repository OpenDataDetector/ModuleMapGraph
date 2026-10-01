/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 *
 * contributors:
 * 2024 Alexis Vallier
 **********************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type module triplet
#endif

#include <iostream>
#include <TTree.h>
#include <MMG/geometric_cuts>
#include <MMG/module_doublet>
#include <MMG/scalar_statistics.hpp>
#include <MMG/triplet_physics.hpp>

//=====================================
template <class T> class module_triplet
//=====================================
{
  private:
    unsigned int _occurence;

    module_doublet<T> _MD12, _MD23;

    T _diff_dydx_min;
    T _diff_dydx_max;
    T _diff_dzdr_min;
    T _diff_dzdr_max;

    T _diff_dydx_sum;
    T _diff_dydx_sumSq;
    T _diff_dzdr_sum;
    T _diff_dzdr_sumSq;

  public:
    std::array<MMGScalarStatistics<T>, 4> physics_statistics;
    std::array<bool, 4> physics_present{};
    std::array<T, 8> physics_bounds() const {
      std::array<T, 8> result;
      for (int j = 0; j < 4; ++j) {
        const auto& s = physics_statistics[j];
        const bool empty = s.count == 0 && std::isinf(s.min) && s.min > 0
                           && std::isinf(s.max) && s.max < 0;
        result[2*j] = physics_present[j] && !empty ? s.min : -std::numeric_limits<T>::infinity();
        result[2*j+1] = physics_present[j] && !empty ? s.max : std::numeric_limits<T>::infinity();
      }
      return result;
    }
    bool has_physics_cuts() const {
      const auto bounds = physics_bounds();
      for (int j = 0; j < 4; ++j)
        if (bounds[2*j] != -std::numeric_limits<T>::infinity() ||
            bounds[2*j+1] != std::numeric_limits<T>::infinity()) return true;
      return false;
    }
    module_triplet ();
    module_triplet (const geometric_cuts<T>&, const geometric_cuts<T>&, const T&, const T&);
//    module_triplet (const TTree_hits<T>&, const TTree_particles<T>&);
    ~module_triplet () {}

    template <class Tf> friend bool operator == (const module_triplet<Tf>&, const module_triplet<Tf>&);
    template <class Tf> friend bool operator != (const module_triplet<Tf>&, const module_triplet<Tf>&);
    // overload for iostream
    template <class Tf> friend std::ostream& operator << (std::ostream&, const module_triplet<Tf>&);
//    friend istream& operator >> (istream&, const module_triplet&);

    void branch (TTree*);
    void set_branch_address (TTree*);

    const inline unsigned int& occurence () const {return _occurence;}
    inline module_doublet<T>& modules12 () {return _MD12;}
    inline module_doublet<T>& modules23 () {return _MD23;}
    inline const module_doublet<T>& modules12 () const {return _MD12;}
    inline const module_doublet<T>& modules23 () const {return _MD23;}

    inline unsigned int& occurence () {return _occurence;}
    const T& diff_dydx_min () const {return _diff_dydx_min;}
    const T& diff_dydx_max () const {return _diff_dydx_max;}
    const T& diff_dzdr_min () const {return _diff_dzdr_min;}
    const T& diff_dzdr_max () const {return _diff_dzdr_max;}

    const T& diff_dydx_sum () const {return _diff_dydx_sum;}
    const T& diff_dzdr_sum () const {return _diff_dzdr_sum;}
    const T& diff_dydx_sumSq () const {return _diff_dydx_sumSq;}
    const T& diff_dzdr_sumSq () const {return _diff_dzdr_sumSq;}

    T& diff_dydx_min () {return _diff_dydx_min;}
    T& diff_dydx_max () {return _diff_dydx_max;}
    T& diff_dzdr_min () {return _diff_dzdr_min;}
    T& diff_dzdr_max () {return _diff_dzdr_max;}

    T& diff_dydx_sum () {return _diff_dydx_sum;}
    T& diff_dzdr_sum () {return _diff_dzdr_sum;}
    T& diff_dydx_sumSq () {return _diff_dydx_sumSq;}
    T& diff_dzdr_sumSq () {return _diff_dzdr_sumSq;}

    bool min_equal_max ();
    bool add_occurence (const geometric_cuts<T>&, const geometric_cuts<T>&, const T&, const T&);
    void add_occurences (const module_triplet<T>&);
    void add_numerical_error ();

    inline bool cuts_dydx (const T& diff_dydx)  {return diff_dydx < _diff_dydx_min  ||  diff_dydx > _diff_dydx_max;}
    inline bool cuts_dzdr (const T& diff_dzdr)  {return diff_dzdr < _diff_dzdr_min  ||  diff_dzdr > _diff_dzdr_max;}
};
