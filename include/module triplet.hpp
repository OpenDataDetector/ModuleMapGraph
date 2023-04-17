/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type module triplet
#endif

#ifndef __module_triplet_hpp
#define __module_triplet_hpp

#ifndef __iostream
#include <iostream>
#endif

#ifndef __TTree_h
#include <TTree.h>
#endif

#ifndef __TTree_particles_hpp
#include <TTree particles> // "particles.hpp"
#endif

#ifndef __geometric_cuts
#include <geometric cuts>
#endif

#ifndef __module_duet
#include <module duet>
#endif

//==============================================
template <class T, class U> class module_triplet
//==============================================
{
  private:
    unsigned int occurence;

    module_duet<double> _MD12, _MD23;

    U _diff_dydx_min;
    U _diff_dydx_max;
    U _diff_dzdr_min;
    U _diff_dzdr_max;

  public:
    module_triplet ();
//    module_triplet (const TTree_hits<T>&, const TTree_particles<T>&);
    ~module_triplet () {}

    template <class Tf, class Uf> friend bool operator == (const module_triplet<Tf,Uf>&, const module_triplet<Tf,Uf>&);
    template <class Tf, class Uf> friend bool operator != (const module_triplet<Tf,Uf>&, const module_triplet<Tf,Uf>&);
    // overload for iostream
    template <class Tf, class Uf> friend std::ostream& operator << (std::ostream&, const module_triplet<Tf,Uf>&);
//    friend istream& operator >> (istream&, const module_triplet&);

    void branch (TTree*);
    void set_branch_address (TTree*);

    module_duet<double>& modules12 () {return _MD12;}
    module_duet<double>& modules23 () {return _MD23;}

    double& diff_dydx_min () {return _diff_dydx_min;}
    double& diff_dydx_max () {return _diff_dydx_max;}
    double& diff_dzdr_min () {return _diff_dzdr_min;}
    double& diff_dzdr_max () {return _diff_dzdr_max;}

//    bool add_triplet_occurence (int, int, int, const geometric_cuts<T>& cuts_12, const geometric_cuts<T>& cuts_23, const particle<T>& p, const U&, const U&);
//    inline double
};


#endif