#ifndef __module_map_triplet_hpp
#include "module map triplet.hpp"
#endif


//-------------------------------------------------------------------------------
bool operator == (const module_map_triplet& mmt1, const module_map_triplet& mmt2)
//-------------------------------------------------------------------------------
{
  return (mmt1.m_ModMap == mmt2.m_ModMap);
}


//-------------------------------------------------------------------------------
bool operator != (const module_map_triplet& mmt1, const module_map_triplet& mmt2)
//-------------------------------------------------------------------------------
{
  return !(mmt1.m_ModMap == mmt2.m_ModMap);
}


//----------------------------------------------------
void module_map_triplet::save_TTree (string MM_output)
//----------------------------------------------------
{
  clock_t start, end;
  start = clock();

  int long module1, module2, module3;
  module1 = module2 = module3 = 0;
  module_triplet ModuleTriplet;

  cout << "Save the module map as " << MM_output << endl;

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
  int size = m_ModMap.size();
  int count = 0;

  for (pair <const vector<int long>, module_triplet >  &MMentry : m_ModMap)
    { module1 = MMentry.first[0]; //mmentry.first[0];
      module2 = MMentry.first[1];
      module3 = MMentry.first[2];

      vector<int long> triplet = {module1, module2, module3};
      ModuleTriplet = MMentry.second;

      treeModuleTriplets -> Fill();
    }

  RootFile -> cd ();
  treeModuleTriplets -> Write ();
  //  delete treeModuleTriplets;
  RootFile -> Close (); // also deletes TTree if not already deleted

  end = clock ();
  cout << "Module Map saved to disk" << endl;
  cout<<"cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << endl;
}


//---------------------------------------------------
void module_map_triplet::read_TTree (string MM_input)
//---------------------------------------------------
{
  clock_t start, end;
  start = clock();

  long int module1, module2, module3;
  module_triplet ModuleTriplet;

  cout << "Read the Module Map in " << MM_input << endl;
  TFile* RootFile = TFile::Open (MM_input.c_str(), "READ");
  if (!RootFile) throw invalid_argument ("Cannot open file " + MM_input);

  TTree* treeModuleTriplets = (TTree*) RootFile -> Get ("TreeModuleTriplet");

  //Set up the branches
  treeModuleTriplets -> SetBranchAddress ("Module1", &module1);
  treeModuleTriplets -> SetBranchAddress ("Module2", &module2);
  treeModuleTriplets -> SetBranchAddress ("Module3", &module3);
  ModuleTriplet.set_branch_address (treeModuleTriplets);

  int nb_entries = treeModuleTriplets -> GetEntries();
  cout << "nb entries = " << nb_entries << endl;

  for (int connection=0; connection < nb_entries; connection++)
//  for (int connection=0; connection < 2; connection++) // for cout option
    {
      treeModuleTriplets -> GetEntry (connection);
      vector<int long> triplet = {module1, module2, module3};

      m_ModMap[triplet] = ModuleTriplet;
      if (!connection) cout << m_ModMap[triplet];
    }

  RootFile -> Close ("R");

  end = clock();
  cout << "Module Map loaded in memory" << endl;
  cout<<"cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << endl;
}