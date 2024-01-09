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

#include <iostream>
#include <TTree.h>
#include <geometric_cuts>
#include <module_doublet>

//==============================================
template <class T, class U> class module_triplet
//==============================================
{
  private:
    unsigned int _occurence;

    module_doublet<double> _MD12, _MD23;

    U _diff_dydx_min;
    U _diff_dydx_max;
    U _diff_dzdr_min;
    U _diff_dzdr_max;

  public:
    module_triplet ();
    module_triplet (const geometric_cuts<T>&, const geometric_cuts<T>&, const U&, const U&);
//    module_triplet (const TTree_hits<T>&, const TTree_particles<T>&);
    ~module_triplet () {}

    template <class Tf, class Uf> friend bool operator == (const module_triplet<Tf,Uf>&, const module_triplet<Tf,Uf>&);
    template <class Tf, class Uf> friend bool operator != (const module_triplet<Tf,Uf>&, const module_triplet<Tf,Uf>&);
    // overload for iostream
    template <class Tf, class Uf> friend std::ostream& operator << (std::ostream&, const module_triplet<Tf,Uf>&);
//    friend istream& operator >> (istream&, const module_triplet&);

    void branch (TTree*);
    void set_branch_address (TTree*);

    const inline unsigned int& occurence () const {return _occurence;}
    inline module_doublet<double>& modules12 () {return _MD12;}
    inline module_doublet<double>& modules23 () {return _MD23;}
    inline const module_doublet<double>& modules12 () const {return _MD12;}
    inline const module_doublet<double>& modules23 () const {return _MD23;}

    inline unsigned int& occurence () {return _occurence;}
    const double& diff_dydx_min () const {return _diff_dydx_min;}
    const double& diff_dydx_max () const {return _diff_dydx_max;}
    const double& diff_dzdr_min () const {return _diff_dzdr_min;}
    const double& diff_dzdr_max () const {return _diff_dzdr_max;}

    double& diff_dydx_min () {return _diff_dydx_min;}
    double& diff_dydx_max () {return _diff_dydx_max;}
    double& diff_dzdr_min () {return _diff_dzdr_min;}
    double& diff_dzdr_max () {return _diff_dzdr_max;}

    bool min_equal_max ();
    bool add_occurence (const geometric_cuts<U>&, const geometric_cuts<U>&, const U&, const U&);
    void add_occurence (const module_triplet<T,U>&);
};
