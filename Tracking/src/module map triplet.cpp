#ifndef __module_map_triplet_hpp
#include "module map triplet.hpp"
#endif


//----------------------------------------------------
void module_map_triplet::save_TTree (string MM_output)
//----------------------------------------------------
{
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

//  ModuleTriplet.branch (treeModuleTriplets);

}


//---------------------------------------------------
void module_map_triplet::read_TTree (string MM_input)
//---------------------------------------------------
{
  clock_t start, end;
  start = clock();

  ULong64_t module1, module2, module3;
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

  cout << "nb entries = " << treeModuleTriplets -> GetEntries() << endl;

  for (int connection=0; connection < treeModuleTriplets -> GetEntries(); connection++)
//  for (int connection=0; connection < 2; connection++) // for cout option
    {
      treeModuleTriplets -> GetEntry (connection);
      vector<int long> triplet = {module1, module2, module3};

      m_ModMap[triplet] = ModuleTriplet;
//      cout << m_ModMap[triplet];
    }

  end = clock();
  cout << "Module Map loaded in memory" << endl;
  cout<<"cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << endl;
}