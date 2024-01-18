/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2023 ROUGIER Charline
 * copyright © 2023,2024 COLLARD Christophe
 * copyright © 2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type geometric cuts
#endif

#include <iostream>
#include <TTree_hits>
#include <TMath.h>

//======================================
template <class DT> class geometric_cuts
//======================================
{
  private:
    DT _z0;
    DT _dphi;
    DT _phi_slope;
    DT _deta;

  public:
    geometric_cuts () {}
    geometric_cuts (DT, DT, DT, DT);
    template<class T> geometric_cuts (const TTree_hits<T,DT>&, const int&, const int&);
    ~geometric_cuts () {}

    void branch (TTree*, const std::string&, const std::string&);
    void set_branch_address (TTree*, const std::string&, const std::string&);

    template <class DTf> friend bool operator == (const geometric_cuts<DTf>&, const geometric_cuts<DTf>&);
    template <class DTf> friend bool operator != (const geometric_cuts<DTf>&, const geometric_cuts<DTf>&);
    template <class DTf> friend std::ostream& operator << (std::ostream&, const geometric_cuts<DTf>&);

    inline const DT& z0 () const {return _z0;}
    inline const DT& d_phi () const {return _dphi;}
    inline const DT& phi_slope () const {return _phi_slope;}
    inline const DT& d_eta () const {return _deta;}

    inline DT& z0 () {return _z0;}
    inline DT& d_phi () {return _dphi;}
    inline DT& phi_slope () {return _phi_slope;}
    inline DT& d_eta () {return _deta;}

    bool check_cut_values () const;
    void min (const geometric_cuts<DT>&);
    void max (const geometric_cuts<DT>&);
    inline bool min_cuts (const geometric_cuts<DT>& cuts) {return _z0 > cuts._z0 || _dphi > cuts._dphi || _phi_slope > cuts._phi_slope || _deta > cuts._deta;}
    inline bool max_cuts (const geometric_cuts<DT>& cuts) {return _z0 < cuts._z0 || _dphi < cuts._dphi || _phi_slope < cuts._phi_slope || _deta < cuts._deta;}
};
