#ifndef __module_map_triplet_hpp
#include "module map triplet.hpp"
#endif


//--------------------------------------------------
void module_map_triplet::read_TTree (string inputMM)
//--------------------------------------------------
{
  clock_t start, end;
  start = clock();

  cout << "Read the Module Map in " << inputMM << endl;
  TFile* RootFile = TFile::Open (inputMM.c_str(), "READ");
  if (!RootFile) throw invalid_argument ("Cannot open file " + inputMM);

  TTree* treeModuleTriplets = (TTree*) RootFile -> Get ("TreeModuleTriplet");

  ULong64_t module1;
  ULong64_t module2;
  ULong64_t module3;

  module_triplet ModuleTriplet;

  //Set up the branch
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