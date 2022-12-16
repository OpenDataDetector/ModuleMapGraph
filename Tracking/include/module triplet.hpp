#ifndef __module_triplet_hpp
#define __module_triplet_hpp

#ifndef __iostream
#include <iostream>
#endif

#ifndef __TTree_h
#include <TTree.h>
#endif

#ifndef __particles_hpp
#include <particles> // "particles.hpp"
#endif

//=====================================
template <class T> class module_triplet
//=====================================
{
  private:
    unsigned int occurence;
    double z0_max_12;
    double z0_min_12;
    double _dphi_max_12;
    double _dphi_min_12;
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

    double diff_dzdr_max;
    double diff_dzdr_min;
    double diff_dydx_max;
    double diff_dydx_min;

    particles<T> ModuleTriplet_particlesInfo;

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

    double& dphi_min_12 () {return _dphi_min_12;}
    double& dphi_max_12 () {return _dphi_max_12;}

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

    double diff_dzdr_max;
    double diff_dzdr_min;
    double diff_dydx_max;
    double diff_dydx_min;

//    inline double
*/
};


#endif