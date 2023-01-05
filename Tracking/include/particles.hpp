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

#ifndef __particle_hpp
#include "particle.hpp"
#endif

using namespace std;

//=============
class particles
//=============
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
    vector<float>* eta;
    vector<float>* phi;
    vector<float>* pT;
    vector<float>* v_x;
    vector<float>* v_y;
    vector<float>* v_z;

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
    particles& operator = (const particles&);
    friend bool operator == (const particles&, const particles&);
    friend bool operator != (const particles&, const particles&);

    // overload for iostream
    friend ostream& operator << (ostream&, const particles&);
//    friend istream& operator >> (istream&, const particle&);

    void branch (TTree*);
    void set_branch_address (TTree*);
    void save_TTree (string);
    void read_TTree (string);
    void push_back (particle&);
    void save_csv (string);
    void read_csv (string);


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
