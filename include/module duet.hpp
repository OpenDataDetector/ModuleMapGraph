/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type module duet
#endif

#ifndef __module_duet_hpp
#define __module_duet_hpp

#ifndef __iostream
#include <iostream>
#endif
#include <iomanip>

#ifndef __TTree_h
#include <TTree.h>
#endif

#ifndef __particles_hpp
#include <particles> // "particles.hpp"
#endif

#ifndef __geometric_cuts
#include <geometric cuts>
#endif

//==================================
template <class T> class module_duet
//==================================
{
  private:
    T _z0_min;
    T _z0_max;
    T _dphi_min;
    T _dphi_max;
    T _phi_slope_min;
    T _phi_slope_max;
    T _deta_min;
    T _deta_max;

  public:
    module_duet ();
    module_duet (const geometric_cuts<float>&);
    ~module_duet () {}

    template <class Tf> friend bool operator == (const module_duet<Tf>&, const module_duet<Tf>&);
    template <class Tf> friend bool operator != (const module_duet<Tf>&, const module_duet<Tf>&);
    // overload for iostream
    template <class Tf> friend std::ostream& operator << (std::ostream&, const module_duet<Tf>&);
//    friend istream& operator >> (istream&, const module_triplet&);

    // overload for iostream
    template <class Tf> friend std::ostream& operator << (std::ostream&, const module_duet<Tf>&);

    void branch (TTree*, const std::string&);
    void set_branch_address (TTree*, const std::string&);

    T& z0_min () {return _z0_min;}
    T& z0_max () {return _z0_max;}
    T& dphi_min () {return _dphi_min;}
    T& dphi_max () {return _dphi_max;}
    T& phi_slope_min () {return _phi_slope_min;}
    T& phi_slope_max () {return _phi_slope_max;}
    T& deta_min () {return _deta_min;}
    T& deta_max () {return _deta_max;}

    bool add_occurence (const geometric_cuts<T>&);
};


#endif