/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_MODULE_MAP_TRIPLET_CPP_
#define TRACKING_MODULE_MAP_TRIPLET_CPP_

#include "module map triplet.hpp"


/*
//--------------------------------------------
template <class Tf>
bool operator += (const module_triplet<T>& mt)
//--------------------------------------------
{
  if( isnan(mt.modules12().z0_12) || isnan(z0_23)){
        std::cout<<"Error : z0 Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(dphi_12) || isnan(dphi_23)){
        std::cout<<"Error : dphi Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(phiSlope_12) || isnan(phiSlope_23) ){
        std::cout<<"Error : phiSlope Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(deta_12) || isnan(deta_23) ){
        std::cout<<"Error : deta Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isnan(diff_dydx)){
        std::cout<<"Error : diff_dydx Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isnan(diff_dzdr)){
        std::cout<<"Error : diff_dzdr Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(z0_12) || isinf(z0_23) ){
        std::cout<<"Error : z0 is infinite , you cannot add the link to the module map. "<<std::endl;
        return false;
    }
    if( isinf(dphi_12) || isinf(dphi_23)){
        std::cout<<"Error : dphi is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(phiSlope_12) || isinf(phiSlope_23)){
        std::cout<<"Error : phiSlope is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(deta_12) || isinf(deta_23) ){
        std::cout<<"Error : deta is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(diff_dzdr) ){
        std::cout<<"Error : diff_dzdr is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(diff_dydx)){
        std::cout<<"Error : diff_dydx is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
}
*/


//---------------------------------------------------------------------------------------------
template <class Tf, class Uf>
bool operator == (const module_map_triplet<Tf,Uf>& mmt1, const module_map_triplet<Tf,Uf>& mmt2)
//---------------------------------------------------------------------------------------------
{
  return (mmt1._ModMap == mmt2._ModMap);
}


//---------------------------------------------------------------------------------------------
template <class Tf, class Uf>
bool operator != (const module_map_triplet<Tf,Uf>& mmt1, const module_map_triplet<Tf,Uf>& mmt2)
//---------------------------------------------------------------------------------------------
{
  return !(mmt1._ModMap == mmt2._ModMap);
}


//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T, class U>
bool module_map_triplet<T,U>::add_triplet_occurence (const int& mod1, const int& mod2, const int& mod3, const geometric_cuts<T>& cuts12, const geometric_cuts<T>& cuts23, const particle<T>& p, const U& diff_dydx, const U& diff_dzdr)
//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  bool new_particle = true;
  std::vector<uint64_t> triplet {mod1, mod2, mod3};
  int nb_particles = p.size();

  if (_ModMap.find (triplet) != _ModMap.end() ) {
    module_triplet<T,U> *module_triplet = &_ModMap.at(triplet);

    for (int i=0; i<p->size(); i++) {
      if (p -> eta() == p.eta())
        if (p -> pT() == p.pT())
          new_particle = false;

    }

  }

  return new_particle;
}


//--------------------------------------------------------------
template <class T, class U>
void module_map_triplet<T,U>::save_TTree (std::string MM_output)
//--------------------------------------------------------------
{
  clock_t start, end;
  start = clock();

  int long module1, module2, module3;
  module1 = module2 = module3 = 0;
  module_triplet<T,U> ModuleTriplet;

  std::cout << "Save the module map as " << MM_output << std::endl;

  //  string path_RootFile = joinPaths(outputDir, MMname);
  TFile* RootFile = TFile::Open (MM_output.c_str(), "RECREATE");
  TTree* treeModuleTriplets = new TTree ("TreeModuleTriplet", "Tree containing the module triplet' features");

  //Set up the branches
  treeModuleTriplets -> Branch ("Module1", &module1, "Module1/l");
  treeModuleTriplets -> Branch ("Module2", &module2, "Module2/l");
  treeModuleTriplets -> Branch ("Module3", &module3, "Module3/l");

  ModuleTriplet.branch (treeModuleTriplets);

  //Save module per module connection in the MM (because of the 1GB limit per buffer in ROOT)
  //    int c = 0;
  int size = _ModMap.size();
  int count = 0;

//  for (pair <const vector<int long>, module_triplet<T> >  &MMentry : _ModMap)
  for (std::pair <const std::vector<uint64_t>, module_triplet<T,U> >  &MMentry : _ModMap)
    { module1 = MMentry.first[0]; //mmentry.first[0];
      module2 = MMentry.first[1];
      module3 = MMentry.first[2];

      std::vector<int long> triplet = {module1, module2, module3};
      ModuleTriplet = MMentry.second;

      treeModuleTriplets -> Fill();
    }

  RootFile -> cd ();
  treeModuleTriplets -> Write ();
  //  delete treeModuleTriplets;
  RootFile -> Close (); // also deletes TTree if not already deleted

  end = clock ();
  std::cout << "Module Map saved to disk" << std::endl;
  std::cout << "cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
}


//-------------------------------------------------------------
template <class T, class U>
void module_map_triplet<T,U>::read_TTree (std::string MM_input)
//-------------------------------------------------------------
{
  clock_t start, end;
  start = clock();

  unsigned long long module1, module2, module3;
  module_triplet<T,U> ModuleTriplet;

  std::cout << "Read the Module Map in " << MM_input << std::endl;
  TFile* RootFile = TFile::Open (MM_input.c_str(), "READ");
  if (!RootFile) throw std::invalid_argument ("Cannot open file " + MM_input);

  TTree* treeModuleTriplets = (TTree*) RootFile -> Get ("TreeModuleTriplet");

  //Set up the branches
  treeModuleTriplets -> SetBranchAddress ("Module1", &module1);
  treeModuleTriplets -> SetBranchAddress ("Module2", &module2);
  treeModuleTriplets -> SetBranchAddress ("Module3", &module3);

  ModuleTriplet.set_branch_address (treeModuleTriplets);

  int nb_entries = treeModuleTriplets -> GetEntries();
  std::cout << "nb entries = " << nb_entries << std::endl;

  for (int connection=0; connection < nb_entries; connection++)
    { treeModuleTriplets -> GetEntry (connection);
      std::vector<uint64_t> triplet = {module1, module2, module3};

//      _ModMap[triplet] = ModuleTriplet;
      _ModMap.insert (std::pair<std::vector<uint64_t>, module_triplet<T,U>> (triplet, ModuleTriplet));
    }

  RootFile -> Close ("R");

  end = clock();
  std::cout << "Module Map loaded in memory" << std::endl;
  std::cout << "cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
}

#endif
