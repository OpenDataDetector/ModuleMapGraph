#include <MMG/module_triplet>
#include <TFile.h>
#include <cassert>

int main(int argc, char** argv) {
  assert(argc == 2);
  {
    TFile file(argv[1], "RECREATE");
    TTree tree("TreeModuleTriplet", "test");
    module_triplet<double> value;
    value.branch(&tree);
    for (auto& stat : value.physics_statistics) { stat.add(1); stat.add(3); }
    tree.Fill();
    for (auto& stat : value.physics_statistics) {
      stat = {};
      for (int i = 0; i < 99; ++i) stat.add(0);
      stat.add(100);
    }
    tree.Fill();
    for (auto& stat : value.physics_statistics) stat = {};
    tree.Fill();
    tree.Write();
  }
  TFile file(argv[1]);
  auto* tree = file.Get<TTree>("TreeModuleTriplet");
  assert(tree);
  module_triplet<double> loaded;
  loaded.set_branch_address(tree);
  tree->GetEntry(0);
  for (const auto& stat : loaded.physics_statistics) {
    assert(stat.count == 2 && stat.sum == 4 && stat.sumSq == 10);
  }
  module_triplet<double> merged;
  merged.add_occurences(loaded);
  merged.add_occurences(loaded);
  for (const auto& stat : merged.physics_statistics) {
    assert(stat.count == 4 && stat.sum == 8 && stat.sumSq == 20);
  }

  tree->SetBranchStatus("*_count", 0);
  tree->SetBranchStatus("*_sum", 0);
  tree->SetBranchStatus("*_sumSq", 0);
  tree->SetBranchStatus("*sum_*", 0);
  tree->SetBranchStatus("*sumSq_*", 0);
  auto* inference = tree->CloneTree();
  inference->SetDirectory(nullptr);
  module_triplet<double> bounds_only;
  bounds_only.set_branch_address(inference);
  inference->GetEntry(0);
  assert(bounds_only.has_physics_cuts());
  const auto bounds = bounds_only.physics_bounds();
  for (int j = 0; j < 4; ++j) {
    assert(bounds_only.physics_statistics[j].count == 0);
    assert(bounds[2*j] == 1 && bounds[2*j+1] == 3);
  }
  inference->GetEntry(2);
  assert(!bounds_only.has_physics_cuts());
  delete inference;
}
