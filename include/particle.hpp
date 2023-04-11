/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

/*! \class particle
    \brief particle library \n

    \htmlonly 
    <FONT color="#838383">

    insert license
    </FONT>
    \endhtmlonly

    Particle data  \n
    \param event_id event id (extrated from filename)
    \param particle_ID unique tag to recognize a particle (combination of subevent and barcode)

    \authors copyright \htmlonly &#169; \endhtmlonly 2022 Christophe COLLARD \n
             copyright \htmlonly &#169; \endhtmlonly 2022 Charline Rougier \n
             copyright \htmlonly 2022 Centre National de la Recherche Scientifique \endhtmlonly \n
             copyright \htmlonly 2022 Universit&#233; Paul Sabatier, Toulouse 3 \endhtmlonly \n
             copyright \htmlonly &#169; 1999, 2000, 2001, 2002, 2003, 2004, 2005, 2006, 2007 Laboratoire des 2 infinis de Toulouse (L2ITV) \endhtmlonly \n
             copyright \htmlonly &#169; 2012 Centre d'Elaboration de Mat&#233;riaux et d'Etudes Structurales (CEMES - CNRS) \endhtmlonly \n
    \version 1.1
    \date 2022
    \bug none
    \warning none
*/

#ifndef __cplusplus
#error Must use C++ for the type particle
#endif

#ifndef __particle_hpp
#define __particle_hpp


#ifndef __iostream
#include <iostream>
#endif

#ifndef __fstream
#include <fstream>
#endif

#ifndef __assert_h
#include <assert.h>
#endif

#ifndef __vector
#include <vector>
#endif

#ifndef __TTree_h
#include <TTree.h>
#endif

//===============================
template <class T> class particle
//===============================
{
  private:
    int _event_id;
    int long _particle_ID;
    int _subevent; //PU or HS
    int _barcode;
//    T _p_x, _p_y, _p_z;
    int _N_SP; //on different modules, e.g split SPs = 1
    int _pdgID;
    T _eta;
//    T _phi;
    T _pT;
    // position of the vertex relative to the particle
    T _v_x, _v_y, _v_z;

    std::pair<double,double> _cut_z0; //two entries per index: 12 and 23
    std::pair<double,double> _cut_dphi;
    std::pair<double,double> _cut_phiSlope;
    std::pair<double,double> _cut_deta;

    double _cut_diff_dzdr;
    double _cut_diff_dxdy;

//    vector<float>* px, py, pz;

  public:
    particle () {}
    particle (const std::map<std::string,int>&, std::string);
    particle (const int&, const int long&, const int&, const int&, const int&, const int&, const T&, const T&, const T&, const T&, const T&, const std::pair<double,double>&, const std::pair<double,double>&, const std::pair<double,double>&, const std::pair<double,double>&, const double&, const double&);
//    particle (const int long&, const int&, const int&, const int&, const int&, const T&, const T&, const T&, const T&, const T&, const T&, const std::pair<double,double>&, const std::pair<double,double>&, const std::pair<double,double>&, const std::pair<double,double>&);//, const double&, const double&);
    ~particle () {}

    template <class Tf> friend bool operator == (const particle<Tf>&, const particle<Tf>&);
    template <class Tf> friend bool operator != (const particle<Tf>&, const particle<Tf>&);
    // overload for iostream
    template <class Tf> friend std::ostream& operator << (std::ostream&, const particle<Tf>&);
//    friend istream& operator >> (istream&, const particle&);

    inline const int& event_id () const {return _event_id;}
    inline uint64_t particle_ID () const {return _particle_ID;}
    inline int& subevent () {return _subevent;}
    inline int& barcode () {return _barcode;}
//    inline T& p_x () {return _p_x;}
//    inline T& p_y () {return _p_y;}
//    inline T& p_z () {return _p_z;}
    inline int& N_SP () {return _N_SP;}
    inline int& pdgID () {return _pdgID;}
    inline T& eta () {return _eta;}
//    inline T& phi () {return _phi;}
    inline T& pT () {return _pT;}
    inline T& v_x () {return _v_x;}
    inline T& v_y () {return _v_y;}
    inline T& v_z () {return _v_z;}

    inline std::pair<double,double> cut_z0 () {return _cut_z0;}
    inline std::pair<double,double> cut_dphi () {return _cut_dphi;}
    inline std::pair<double,double> cut_phiSlope () {return _cut_phiSlope;}
    inline std::pair<double,double> cut_deta () {return _cut_deta;}

    inline double& cut_diff_dzdr () {return _cut_diff_dzdr;}
    inline double& cut_diff_dxdy () {return _cut_diff_dxdy;}

    void save_csv (std::ofstream&);
    bool read_csv (const std::map<std::string,int>&, std::ifstream&);

//    struct_ModuleTriplet_particlesInfo(): event_id{},
//    particle_ID{}, subevent{},
//    barcode{},
//    N_SP{}, pdgID{},
//    eta{}, phi{}, 
//    pT{}, v_x{},
//    v_y{}, v_z{},
//    cut_z0{}, 
//    cut_dphi{}, 
//    cut_phiSlope{}, 
//    cut_deta{},
//    cut_diff_dzdr{}, cut_diff_dxdy{} {}
};

#endif
