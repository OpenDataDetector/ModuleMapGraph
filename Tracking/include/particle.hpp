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

using namespace std;

class particles;

//============
class particle
//============
{
  friend particles;

  private:
    int event_id;
    int long particle_id;
    int subevent; //PU or HS
    int barcode;
    float p_x, p_y, p_z;
    int N_SP; //on different modules, e.g split SPs = 1
    int pdgID;
    float eta;
    float phi;
    float pT;
    float v_x, v_y, v_z;

    pair<double,double> cut_z0; //two entries per index: 12 and 23
    pair<double,double> cut_dphi;
    pair<double,double> cut_phiSlope;
    pair<double,double> cut_deta;

    double cut_diff_dzdr;
    double cut_diff_dxdy;

//    vector<float>* px, py, pz;

  public:
    particle () {}
    particle (string);
    ~particle () {}

    // overload for iostream
    friend ostream& operator << (ostream&, const particle&);
//    friend istream& operator >> (istream&, const particle&);

    int& event_id_ref () {return event_id;}
    int& subevent_ref () {return subevent;}
    long int& particle_id_ref () {return particle_id;}

    void branch (TTree*);
    void set_branch_address (TTree*);
    bool read_csv (ifstream&);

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
