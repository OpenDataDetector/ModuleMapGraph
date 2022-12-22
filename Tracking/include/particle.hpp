/*! \class particle
    \brief particle library \n

    \htmlonly 
    <FONT color="#838383">

    insert license
    </FONT>
    \endhtmlonly

    Particle data  \n
    \param event_id event id (extrated from filename)
    \param particle_id unique tag to recognize a particle (combination of subevent and barcode)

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
#error Must use C++ for the type vector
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

template <class T> class particles;

//===============================
template <class T> class particle
//===============================
{
  template <class Tf> friend void particles<Tf>::push_back (const particle<Tf>&);

  private:
    int event_id;
    int long particle_id;
    int subevent; //PU or HS
    int barcode;
    T p_x, p_y, p_z;
    int N_SP; //on different modules, e.g split SPs = 1
    int pdgID;
    T eta;
    T phi;
    T pT;
    T v_x, v_y, v_z;

    std::pair<double,double> cut_z0; //two entries per index: 12 and 23
    std::pair<double,double> cut_dphi;
    std::pair<double,double> cut_phiSlope;
    std::pair<double,double> cut_deta;

    double cut_diff_dzdr;
    double cut_diff_dxdy;

//    vector<float>* px, py, pz;

  public:
    particle () {}
    particle (std::string);
    ~particle () {}

    // overload for iostream
    template <class Tf> friend std::ostream& operator << (std::ostream&, const particle<Tf>&);
//    friend istream& operator >> (istream&, const particle&);

    void branch (TTree*);
    void set_branch_address (TTree*);
    bool read_csv (std::ifstream&);

//    struct_ModuleTriplet_particlesInfo(): event_id{},
//    particle_id{}, subevent{},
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
