/*! \class particles
    \brief particles library \n

    \htmlonly 
    <FONT color="#838383">

    insert license
    </FONT>
    \endhtmlonly

    Particles are a set of \ref particle data. Each particule is identified by a unique \ref particle_id  \n
    Data are stored in root format.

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

#ifndef __particles_hpp
#define __particles_hpp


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

#ifndef __TFile_h
#include <TFile.h>
#endif

#ifndef __TTree_h
#include <TTree.h>
#endif

#ifndef __boost_type_index_hpp
#include <boost/type_index.hpp>
#endif

#ifndef __particle
#include <particle>
#endif

using namespace std;

//================================
template <class T> class particles
//================================
{
  private:
    // correspondance between eventID and storage position
    vector<int> subevent_table;

    // particles properties
    vector<int>* event_id;
    vector<int long>* particle_id;
    vector<int>* subevent; //PU or HS
    vector<int>* barcode;
    vector<int>* N_SP; //on different modules, e.g split SPs = 1
    vector<int>* pdgID;
    vector<T>* eta;
    vector<T>* phi;
    vector<T>* pT;
    vector<T>* v_x;
    vector<T>* v_y;
    vector<T>* v_z;

    vector<pair<double,double>>* cut_z0; //two entries per index: 12 and 23
    vector<pair<double,double>>* cut_dphi;
    vector<pair<double,double>>* cut_phiSlope;
    vector<pair<double,double>>* cut_deta;

    vector<double>* cut_diff_dzdr;
    vector<double>* cut_diff_dxdy;

//    vector<float>* px, py, pz;
    vector<long int> location;

  public:
    particles ();
    particles (long int);
    ~particles ();

//    particle& operator [] (long int) const;     // returns the address of an element
    particles& operator = (const particles<T>&);
    template <class Tf> friend bool operator == (const particles<Tf>&, const particles<Tf>&);
    template <class Tf> friend bool operator != (const particles<Tf>&, const particles<Tf>&);

    // overload for iostream
    template <class Tf> friend ostream& operator << (ostream&, const particles<Tf>&);
//    friend istream& operator >> (istream&, const particle&);

    void branch (TTree*);
    void set_branch_address (TTree*);
    void save_TTree (string);
    void read_TTree (string);
    void push_back (particle<T>&);
    void save_csv (string);
    void read_csv (string);
    void read_csv_once (string);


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
