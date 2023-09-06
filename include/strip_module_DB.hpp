#ifndef __cplusplus
#error Must use C++ for the type strip module DB
#endif

#include <vector>
#include <TString.h>
#include <TVector3.h>

class StripModuleDB {
  private:

  int nMods;
  std::vector<double> db_x0;
  std::vector<double> db_y0;
  std::vector<double> db_z0;
  std::vector<char> db_barrel_endcap;
  std::vector<char> db_layer_disk;
  std::vector<char> db_eta_module;
  std::vector<char> db_phi_module;

  public:
    StripModuleDB(TString dbFilePath);
    TVector3 GetModPosition(char barrel_endcap, char layer_disk, char eta_module, char phi_module);
    TVector3 GetModPosition(char hardware, char barrel_endcap, char layer_disk, char eta_module, char phi_module);
};
