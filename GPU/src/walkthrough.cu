/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "walkthrough.cuh"

//=====GPU functions for walk through========================================

//-------------------------------------------------------
__global__ void first_vertex (int* ivertex, int* overtex)
//-------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
}

//=====CPU functions for walk through========================================


//----------------------------------------------------------------------------------
template <class T>
CUDA_walkthrough<T>::CUDA_walkthrough (boost::program_options::variables_map &po_vm)
//----------------------------------------------------------------------------------
{
  _events_dir = po_vm["input-dir"].as<std::string>() + "/";
  _output_dir = po_vm["output-dir"].as<std::string>();

  // log all edges events filenames
  std::string log_edges_filenames = "events-edges.txt";
  std::string cmd_edges = "ls " + _events_dir + "|grep event |grep edges.* > " + log_edges_filenames;
  system(cmd_edges.c_str());

  // open files containing events filenames
  std::ifstream e_file (log_edges_filenames);
  if (e_file.fail())
    throw std::invalid_argument("Cannot open file " + log_edges_filenames);

  std::string edges_filename;
  e_file >> edges_filename;

  for (; !e_file.eof();) {
    std::cout << "filename = " << edges_filename << std::endl;
    CUDA_graph<T> G (_events_dir, edges_filename);
    e_file >> edges_filename;
  }

  e_file.close();
}
