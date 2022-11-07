#ifndef __particule_hpp
#define __particule_hpp

#ifndef __iostream
#include <iostream>
#endif

#ifndef __vector
#include <vector>
#endif

#ifndef __TTree_h
#include <TTree.h>
#endif

using namespace std;

//=============
class particule
//=============
{
  private:
    vector<int>* event_id;
    vector<int long>* particule_id;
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

  public:
    particule ();
    ~particule ();

    particule& operator = (const particule&);
    friend bool operator == (const particule&, const particule&);
    friend bool operator != (const particule&, const particule&);

    // overload for iostream
    friend ostream& operator << (ostream&, const particule&);
//    friend istream& operator >> (istream&, const particule&);

    void branch (TTree*);
    void set_branch_address (TTree*);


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
