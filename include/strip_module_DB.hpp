#ifndef __cplusplus
#error Must use C++ for the type strip module DB
#endif

#include <iostream>
#include <TString.h>
#include <TChain.h>
#include <vector>

//======================================
template <class T> class strip_module_DB
//======================================
{
  private:
    int nMods;
    std::vector<T> db_x0;
    std::vector<T> db_y0;
    std::vector<T> db_z0;
    std::vector<char> db_barrel_endcap;
    std::vector<char> db_layer_disk;
    std::vector<char> db_eta_module;
    std::vector<char> db_phi_module;
    std::multimap <int, std::vector<T>> _positions;

  public:
    strip_module_DB (TString dbFilePath);
    const std::vector<T>& get_module_position (const int&, const int&, const int&, const int&, const int&);
    std::vector<T> get_module_position (const int&, const std::string&, const int&, const int&, const int&, const int&);

StripHitPair::StripHitPair(const char& in_hardware, const char& in_barrel_endcap, const char& in_layer_disk,
			   const double& in_spoint_x, const double& in_spoint_y, const double& in_spoint_z,
			   const double& in_cluster1_x, const double& in_cluster1_y, const double& in_cluster1_z,
			   const double& in_cluster2_x, const double& in_cluster2_y, const double& in_cluster2_z,
			   const double& in_module_x, const double& in_module_y, const double& in_module_z,
			   const char& out_hardware, const char& out_barrel_endcap, const char& out_layer_disk,
			   const double& out_spoint_x, const double& out_spoint_y, const double& out_spoint_z,
			   const double& out_cluster1_x, const double& out_cluster1_y, const double& out_cluster1_z,
			   const double& out_cluster2_x, const double& out_cluster2_y, const double& out_cluster2_z,
			   const double& out_module_x, const double& out_module_y, const double& out_module_z)
{
  StripHitPair(StripHitPair::Hit(in_hardware, in_barrel_endcap, in_layer_disk,
				 TVector3(in_spoint_x, in_spoint_y, in_spoint_z),
				 TVector3(in_cluster1_x, in_cluster1_y, in_cluster1_z),
				 TVector3(in_cluster2_x, in_cluster2_y, in_cluster2_z),
				 TVector3(in_module_x, in_module_y, in_module_z)),
	       StripHitPair::Hit(out_hardware, out_barrel_endcap, out_layer_disk,
				 TVector3(out_spoint_x, out_spoint_y, out_spoint_z),
				 TVector3(out_cluster1_x, out_cluster1_y, out_cluster1_z),
				 TVector3(out_cluster2_x, out_cluster2_y, out_cluster2_z),
				 TVector3(out_module_x, out_module_y, out_module_z)));
}

};
