/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * copyright © 2022,2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2022,2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type vertex
#endif

#include <string>

template <class DT> class graph;

//==============================
template <class DT> class vertex
//==============================
{
  template<class DTf> friend void graph<DTf>::save (const std::string&, const std::string&, const bool&);

  protected:
    DT _r;
    DT _phi;
    DT _z;
    DT _eta; 
    DT _r_cluster1;
    DT _phi_cluster1;
    DT _z_cluster1;
    DT _eta_cluster1; 
    DT _r_cluster2;
    DT _phi_cluster2;
    DT _z_cluster2;
    DT _eta_cluster2; 
    int _hit_id;

  public:
    vertex () {_r = _phi = _z = _eta = _hit_id = _r_cluster1 = _phi_cluster1 = _z_cluster1 = _eta_cluster1 = _r_cluster2 = _phi_cluster2 = _z_cluster2 = _eta_cluster2 = _hit_id = 0;}
    vertex (const DT&, const DT&, const DT&, const DT&);
    vertex (const DT&, const DT&, const DT&, const DT&, const DT&, const DT&, const DT&, const DT&, const DT&, const DT&, const DT&, const DT&, const DT&);

    DT& r () {return _r;}
    DT& phi () {return _phi;}
    DT& z () {return _z;}
    DT& eta () {return _eta;}
    DT& r_cluster1 () {return _r_cluster1;}
    DT& phi_cluster1 () {return _phi_cluster1;}
    DT& z_cluster1 () {return _z_cluster1;}
    DT& eta_cluster1 () {return _eta_cluster1;}
    DT& r_cluster2 () {return _r_cluster2;}
    DT& phi_cluster2 () {return _phi_cluster2;}
    DT& z_cluster2 () {return _z_cluster2;}
    DT& eta_cluster2 () {return _eta_cluster2;}
    int& hit_id () {return _hit_id;}
};
