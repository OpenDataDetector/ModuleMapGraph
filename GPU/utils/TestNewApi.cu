#include <boost/program_options.hpp>
#include <common_options>
#include <parameters>
#include <CUDA_graph_creator_new>
#include <colors>
#include <cuda_profiler_api.h>


int main() {
  CUDA_graph_creator<float> graph_creator (512, 0, "non-existing-directory");
  const auto &module_map = graph_creator.get_module_map_doublet();

  CUDA_hit_data<float> input_hits{};

  int *cuda_hit_indices{};

  auto output_edges = graph_creator.build(input_hits, cuda_hit_indices);
}
