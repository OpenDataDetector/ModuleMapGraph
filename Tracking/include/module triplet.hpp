#ifndef __module_triplet_hpp
#define __module_triplet_hpp

#ifndef __iostream
#include <iostream>
#endif

#ifndef __TTree_h
#include <TTree.h>
#endif

#ifndef __particule_hpp
#include "particule.hpp"
#endif

using namespace std;

class module_triplet
{
  private:
    unsigned int occurence;
    double z0_max_12;
    double z0_min_12;
    double dphi_max_12;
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

    particule ModuleTriplet_particlesInfo;

  public:
    module_triplet ();
    ~module_triplet () {}

    void branch (TTree*);
    void set_branch_address (TTree*);

    // overload for iostream
    friend ostream& operator << (ostream&, const module_triplet&);
//    friend istream& operator >> (istream&, const module_triplet&);

    inline unsigned int* occurence_addr () {return &occurence;}
    inline double* z0_max_12_addr () {return &z0_max_12;}
    inline double* z0_min_12_addr () {return &z0_min_12;}
    inline double* dphi_max_12_addr () {return &dphi_max_12;}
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