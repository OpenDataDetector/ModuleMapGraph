/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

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

#ifndef __module_duet
#include <module duet>
#endif

//=====================================
template <class T> class module_triplet
//=====================================
{
  private:
    unsigned int occurence;
    /*
    T _z0_max_12;
    T _z0_min_12;
    T _dphi_max_12;
    T _dphi_min_12;
    T _phi_slope_max_12;
    T _phi_slope_min_12;
    T _deta_max_12;
    T _deta_min_12;

    T z0_max_23;
    T z0_min_23;
    T dphi_max_23;
    T dphi_min_23;
    T phi_Slope_max_23;
    T phi_Slope_min_23;
    T deta_max_23;
    T deta_min_23;

    T diff_dzdr_max;
    T diff_dzdr_min;
    T diff_dydx_max;
    T diff_dydx_min;
*/

// remplacer double par T
//    std::vector<std::string> root_names_MD12 = {"z0max_12", "z0min_12", "dphimax_12", "dphimin_12", "phiSlopemax_12", "phiSlopemin_12", "detamax_12"};
//  treeModuleTriplets -> SetBranchAddress ("detamin_12"}
    module_duet<double> _MD12, _MD23;

    double _diff_dydx_min;
    double _diff_dydx_max;
    double _diff_dzdr_min;
    double _diff_dzdr_max;
    TTree_particles<T> ModuleTriplet_particlesInfo;

  public:
    module_triplet ();
    ~module_triplet () {}

    template <class Tf> friend bool operator == (const module_triplet<Tf>&, const module_triplet<Tf>&);
    template <class Tf> friend bool operator != (const module_triplet<Tf>&, const module_triplet<Tf>&);
    // overload for iostream
    template <class Tf> friend std::ostream& operator << (std::ostream&, const module_triplet<Tf>&);
//    friend istream& operator >> (istream&, const module_triplet&);

    void branch (TTree*);
    void set_branch_address (TTree*);

    module_duet<double>& modules12 () {return _MD12;}
    module_duet<double>& modules23 () {return _MD23;}

/*
    T& z0_min_12 () {return _z0_min_12;}
    T& z0_max_12 () {return _z0_max_12;}
    T& dphi_min_12 () {return _dphi_min_12;}
    T& dphi_max_12 () {return _dphi_max_12;}
    T& phi_slope_min_12 () {return _phi_slope_min_12;}
    T& phi_slope_max_12 () {return _phi_slope_max_12;}
    T& deta_min_12 () {return _deta_min_12;}
    T& deta_max_12 () {return _deta_max_12;}

    double& z0_min_12 () {return _z0_min_12;}
    double& z0_max_12 () {return _z0_max_12;}
    double& dphi_min_12 () {return _dphi_min_12;}
    double& dphi_max_12 () {return _dphi_max_12;}
    double& phi_slope_min_12 () {return _phi_slope_min_12;}
    double& phi_slope_max_12 () {return _phi_slope_max_12;}
    double& deta_min_12 () {return _deta_min_12;}
    double& deta_max_12 () {return _deta_max_12;}
*/
/*
    double dphi_min_12;
    double phi_Slope_max_12;
    double phi_Slope_min_12;
    double deta_max_12;
    double deta_min_12;

    double z0_max_23;
    double z0_min_23;
    double dphi_max_23;
    double dphi_min_23;
    double phi_Slope_max_23;
    double phi_Slope_min_23;
    double deta_max_23;
    double deta_min_23;
*/
    double& diff_dydx_min () {return _diff_dydx_min;}
    double& diff_dydx_max () {return _diff_dydx_max;}
    double& diff_dzdr_min () {return _diff_dzdr_min;}
    double& diff_dzdr_max () {return _diff_dzdr_max;}

//    inline double
};


#endif