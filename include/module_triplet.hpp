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

//=====================================
template <class T> class module_triplet
//=====================================
{
  private:
    unsigned int _occurence;

    T _diff_dydx_min;
    T _diff_dydx_max;
    T _diff_dzdr_min;
    T _diff_dzdr_max;

  public:
    module_triplet ();
    module_triplet (const T&, const T&);
    ~module_triplet () {}

    template <class Tf> friend bool operator == (const module_triplet<Tf>&, const module_triplet<Tf>&);
    template <class Tf> friend bool operator != (const module_triplet<Tf>&, const module_triplet<Tf>&);
    // overload for iostream
    template <class Tf> friend std::ostream& operator << (std::ostream&, const module_triplet<Tf>&);
//    friend istream& operator >> (istream&, const module_triplet&);

    void branch (TTree*);
    void set_branch_address (TTree*);

    const inline unsigned int& occurence () const {return _occurence;}

    inline unsigned int& occurence () {return _occurence;}
    const double& diff_dydx_min () const {return _diff_dydx_min;}
    const double& diff_dydx_max () const {return _diff_dydx_max;}
    const double& diff_dzdr_min () const {return _diff_dzdr_min;}
    const double& diff_dzdr_max () const {return _diff_dzdr_max;}

    double& diff_dydx_min () {return _diff_dydx_min;}
    double& diff_dydx_max () {return _diff_dydx_max;}
    double& diff_dzdr_min () {return _diff_dzdr_min;}
    double& diff_dzdr_max () {return _diff_dzdr_max;}

    bool add_occurence (const T&, const T&);
    void add_occurence (const module_triplet<T>&);
};
