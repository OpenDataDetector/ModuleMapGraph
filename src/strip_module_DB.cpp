
#include <strip_module_DB.hpp>
#include <iostream>
#include <TString.h>
#include <TChain.h>
#include <TVector3.h>

using namespace std;

StripModuleDB::StripModuleDB(TString dbFilePath)
{
  TChain tree("stripModules");
  tree.Add(dbFilePath);
  tree.SetEstimate(tree.GetEntries()+1);
  
  nMods = tree.Draw("x0:y0:z0:barrel_endcap:layer_disk:eta_module:phi_module", "", "goff");
  
  for (int i=0; i<nMods; i++) {
    db_x0           .push_back(tree.GetVal(0)[i]);
    db_y0           .push_back(tree.GetVal(1)[i]);
    db_z0           .push_back(tree.GetVal(2)[i]);
    db_barrel_endcap.push_back(tree.GetVal(3)[i]);
    db_layer_disk   .push_back(tree.GetVal(4)[i]);
    db_eta_module   .push_back(tree.GetVal(5)[i]);
    db_phi_module   .push_back(tree.GetVal(6)[i]);
  }
}

TVector3 StripModuleDB::GetModPosition(char barrel_endcap, char layer_disk, char eta_module, char phi_module)
{
  if (barrel_endcap!=0) {
    TVector3 ret(-9999., -9999., -9999.);
    return ret;
  }
  
  for (int i=0; i<nMods; i++) {
    if (db_barrel_endcap[i]==barrel_endcap &&
	db_layer_disk   [i]==layer_disk    &&
	db_eta_module   [i]==eta_module    &&
	db_phi_module   [i]==phi_module   ) {
      
      TVector3 ret(db_x0[i], db_y0[i], db_z0[i]);
      return ret;
    }
  }
  
  cout << "ERROR: StripModuleDB::GetModPosition: Module not found: "
       << "\tSelection was: barrel_endcap==" << int(barrel_endcap)
       << " && layer_disk==" << int(layer_disk)
       << " && eta_module==" << int(eta_module)
       << " && phi_module==" << int(phi_module)
       << endl;
  exit(1);
}

TVector3 StripModuleDB::GetModPosition(char hardware, char barrel_endcap, char layer_disk, char eta_module, char phi_module)
{
  if (hardware!=2) {
    TVector3 ret(-9999., -9999., -9999.);
    return ret;
  }
  else return GetModPosition(barrel_endcap, layer_disk, eta_module, phi_module);
}
