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
    const std::vector<T>& get_module_position (const int&, char barrel_endcap, char layer_disk, char eta_module, char phi_module);
    const std::vector<T>& get_module_position (const int&, char hardware, char barrel_endcap, char layer_disk, char eta_module, char phi_module);
};
