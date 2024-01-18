/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 RODTGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * copyright © 2022,2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2022,2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type module triplet
#endif

#include <iostream>
#include <TTree.h>
#include <geometric_cuts>
#include <module_doublet>

//===============================================
template <class T, class DT> class module_triplet
//===============================================
{
  private:
    unsigned int _occurence;

    module_doublet<double> _MD12, _MD23;

    DT _diff_dydx_min;
    DT _diff_dydx_max;
    DT _diff_dzdr_min;
    DT _diff_dzdr_max;

  public:
    module_triplet ();
    module_triplet (const geometric_cuts<DT>&, const geometric_cuts<DT>&, const T&, const T&);
//    module_triplet (const TTree_hits<T>&, const TTree_particles<T>&);
    ~module_triplet () {}

    template <class Tf, class DTf> friend bool operator == (const module_triplet<Tf,DTf>&, const module_triplet<Tf,DTf>&);
    template <class Tf, class DTf> friend bool operator != (const module_triplet<Tf,DTf>&, const module_triplet<Tf,DTf>&);
    // overload for iostream
    template <class Tf, class DTf> friend std::ostream& operator << (std::ostream&, const module_triplet<Tf,DTf>&);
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
    bool add_occurence (const geometric_cuts<DT>&, const geometric_cuts<DT>&, const DT&, const DT&);
    void add_occurence (const module_triplet<T,DT>&);
};
