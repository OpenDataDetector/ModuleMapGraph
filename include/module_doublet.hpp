/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * copyright © 2022,2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2022,2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type module duet
#endif

#include <iostream>
#include <iomanip>
#include <TTree.h>
#include <particles> // "particles.hpp"
#include <geometric_cuts>

//======================================
template <class DT> class module_doublet
//======================================
{
  private:
    geometric_cuts<DT> _cuts_min;
    geometric_cuts<DT> _cuts_max;

  public:
    module_doublet ();
//    module_doublet (const geometric_cuts<float>&);
    module_doublet (const geometric_cuts<DT>&);
    ~module_doublet () {}

    template <class DTf> friend bool operator == (const module_doublet<DTf>&, const module_doublet<DTf>&);
    template <class DTf> friend bool operator != (const module_doublet<DTf>&, const module_doublet<DTf>&);
    // overload for iostream
    template <class DTf> friend std::ostream& operator << (std::ostream&, const module_doublet<DTf>&);
//    friend istream& operator >> (istream&, const module_triplet&);

    // overload for iostream
    template <class DTf> friend std::ostream& operator << (std::ostream&, const module_doublet<DTf>&);

    void branch (TTree*, const std::string&);
    void set_branch_address (TTree*, const std::string&);

    inline const DT& z0_min () const {return _cuts_min.z0();}
    inline const DT& z0_max () const {return _cuts_max.z0();}
    inline const DT& dphi_min () const {return _cuts_min.d_phi();}
    inline const DT& dphi_max () const {return _cuts_max.d_phi();}
    inline const DT& phi_slope_min () const {return _cuts_min.phi_slope();}
    inline const DT& phi_slope_max () const {return _cuts_max.phi_slope();}
    inline const DT& deta_min () const {return _cuts_min.d_eta();}
    inline const DT& deta_max () const {return _cuts_max.d_eta();}
    inline geometric_cuts<DT> cuts_min () const {return _cuts_min;}
    inline geometric_cuts<DT> cuts_max () const {return _cuts_max;}
    inline bool cuts (const geometric_cuts<DT> SP_cuts) {return _cuts_min.min_cuts (SP_cuts) || _cuts_max.max_cuts (SP_cuts);}

    inline DT& z0_min () {return _cuts_min.z0();}
    inline DT& z0_max () {return _cuts_max.z0();}
    inline DT& dphi_min () {return _cuts_min.d_phi();}
    inline DT& dphi_max () {return _cuts_max.d_phi();}
    inline DT& phi_slope_min () {return _cuts_min.phi_slope();}
    inline DT& phi_slope_max () {return _cuts_max.phi_slope();}
    inline DT& deta_min () {return _cuts_min.d_eta();}
    inline DT& deta_max () {return _cuts_max.d_eta();}

    inline bool min_equal_max () {return _cuts_min == _cuts_max;}
    bool add_occurence (const geometric_cuts<DT>&);
    void add_occurence (const module_doublet<DT>&);
};
