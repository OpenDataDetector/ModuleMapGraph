#pragma once

#include "TObject.h"
#include "TH2D.h"

#include <map>
#include <utility>
#include <vector>
#include <fstream>

namespace ActsExamples {


struct info{
        long ID;
        std::string hardware;
        int barrel_or_EC;
        int layer;
        int eta_module;
        int phi_module;
        float x_centerMod;
        float y_centerMod;
        float z_centerMod;

    info(): ID(0), hardware(""), barrel_or_EC(3),
        layer(100), eta_module(10000), phi_module(10000),
        x_centerMod(10000.), y_centerMod(10000.), z_centerMod(10000.) {}
};



struct struct_ModuleTriplet_particlesInfo{

    std::vector<int> event_id;
    std::vector<int long> particle_id;
    std::vector<int> subevent; //PU or HS
    std::vector<int> barcode; 
    std::vector<int> N_SP; //on different modules, e.g split SPs = 1
    std::vector<int> pdgID;
    std::vector<float> eta;
    std::vector<float> phi;
    std::vector<float> pT;
    std::vector<float> v_x;
    std::vector<float> v_y;
    std::vector<float> v_z;
    

    std::vector<std::pair<double,double>> cut_z0; //two entries per index: 12 and 23
    std::vector<std::pair<double,double>> cut_dphi;
    std::vector<std::pair<double,double>> cut_phiSlope;
    std::vector<std::pair<double,double>> cut_deta;

    std::vector<double> cut_diff_dzdr;
    std::vector<double> cut_diff_dxdy;

    struct_ModuleTriplet_particlesInfo(): event_id{},
    particle_id{}, subevent{},
    barcode{},
    N_SP{}, pdgID{},
    eta{}, phi{}, 
    pT{}, v_x{},
    v_y{}, v_z{},
    cut_z0{}, 
    cut_dphi{}, 
    cut_phiSlope{}, 
    cut_deta{},
    cut_diff_dzdr{}, cut_diff_dxdy{} {}

};


struct ModuleTriplet {
    unsigned int occurence;
    double z0max_12;
    double z0min_12;
    double dphimax_12;
    double dphimin_12;
    double phiSlopemax_12;
    double phiSlopemin_12;
    double detamax_12;
    double detamin_12;

    double z0max_23;
    double z0min_23;
    double dphimax_23;
    double dphimin_23;
    double phiSlopemax_23;
    double phiSlopemin_23;
    double detamax_23;
    double detamin_23;

    double diff_dzdr_max;
    double diff_dzdr_min;
    double diff_dydx_max;
    double diff_dydx_min;

    struct_ModuleTriplet_particlesInfo ModuleTriplet_particlesInfo;


    ModuleTriplet() : occurence(0),
      z0max_12(-999), z0min_12(999),
      dphimax_12(-999), dphimin_12(999),
      phiSlopemax_12(-999), phiSlopemin_12(999),
      detamax_12(-999), detamin_12(999),
      z0max_23(-999), z0min_23(999),
      dphimax_23(-999), dphimin_23(999),
      phiSlopemax_23(-999), phiSlopemin_23(999),
      detamax_23(-999), detamin_23(999) ,
      diff_dzdr_max(-999), diff_dzdr_min(999),
      diff_dydx_max(-999), diff_dydx_min(999), ModuleTriplet_particlesInfo() {}
  };


class ModuleMapTriplet : public TObject
{
    public:
        //bool Insert(const int long& mod1, const int long& mod2, const ModuleTriplet& modPair);
        bool AddTripletOccurence(const int long& mod1, const int long& mod2, const int long& mod3,
                       const double& z0_12, const double& dphi_12, const double& phiSlope_12, const double& deta_12,
                       const double& z0_23, const double& dphi_23, const double& phiSlope_23, const double& deta_23,
                       const double& diff_dzdr, const double& diff_dydx,
                       const int event_id, const int long particle_id, const int subevent,  const int barcode,
                       const int N_SP, const int pdgID, const float eta, const float phi, const float pT,
                       const float v_x, const float v_y, const float v_z);

                       
        bool Contains(const int long& mod1, const int long& mod2, const int long& mod3);
        
        const ModuleTriplet& At(const int long& mod1, const int long& mod2, const int long& mod3) const;
        void Merge(const ModuleMapTriplet& mm);
        void Sort(const ModuleMapTriplet& mm);
        void to_pandasDataframe(std::string outputDir, std::string dfName);
        const std::map< std::vector<int long> , ModuleTriplet >& Map() const {return m_ModMap;};
        std::map< std::vector<int long> , ModuleTriplet >& Mapy() {return m_ModMap;};
        void study(std::string outputDir, std::string nameGeoInfo);
        //copy a moduleTriplet
        void copy(const ModuleMapTriplet& mm0);
        ModuleTriplet duplicate(const ModuleMapTriplet& mm0);
        bool writeTTree(std::string outputDir, std::string MMname);
        bool readTTree(std::string inputMM);

        std::multimap<long,struct info> get_geometry_information(std::string nameGeoInfo);
        bool pass_conference_cuts(float pT, int barcode, float eta, float vr, int pdgID);

    private:
        std::map< std::vector<int long> , ModuleTriplet > m_ModMap;
        //TH2D *th2d_doublet_rz_source;
        //TH2D *th2d_doublet_rz_destination;

    ClassDef(ModuleMapTriplet,1); 
};



inline bool ModuleMapTriplet::pass_conference_cuts(float pT, int barcode, float eta, float vr, int pdgID){


    if (pT < 1.) return false; // cut at 1 GeV
    if (barcode >= 200000) return false; //remove secondaries
    if (std::abs(pdgID) == 11) return false; //remove electrons
    if (std::abs(eta) > 4) return false; // remove marginal particles
    if (vr > 260) return false; // remove marginal particles

    return true;
}


inline std::multimap<long,struct info> ModuleMapTriplet::get_geometry_information(std::string nameGeoInfo){
    
    //Create a map linking a module ID to a the struct info

    std::multimap<long,struct info> map_ID_info;

    std::fstream geoIDinfo;
    geoIDinfo.open(nameGeoInfo, std::ios::in);
    //['hardware','barrel_endcap','layer_disk','eta_module','phi_module',"centerMod_z","centerMod_x","centerMod_y","ID","side"]
    std::string hardware;
    int barrel_endcap, layer_disk, eta_module, phi_module, side;
    float centerMod_z, centerMod_x, centerMod_y;
    long ID;

    while ( geoIDinfo.good() ) {
        geoIDinfo >> hardware >> barrel_endcap >> 
                    layer_disk >> eta_module >> phi_module >> 
                    centerMod_z >> centerMod_x >> centerMod_y >>
                    ID >> side;
        if (side == 1 ) continue;

        auto it = map_ID_info.find(ID);
        if (it == map_ID_info.end()){ // new geo ID, there are duplicates in the file (because the file is not well done :( )
            info infoID;
            infoID.ID = ID;
            infoID.hardware = hardware;
            infoID.barrel_or_EC = barrel_endcap;
            infoID.layer = layer_disk;
            infoID.eta_module = eta_module;
            infoID.phi_module = phi_module;
            infoID.x_centerMod = centerMod_x;
            infoID.y_centerMod = centerMod_y;
            infoID.z_centerMod = centerMod_z;
            map_ID_info.insert(std::pair<long,struct info>(ID, infoID));
         }
    }

    return map_ID_info;
}

}