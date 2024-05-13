/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include <time.h>
#include <iostream>
#include <string>
#include <boost/program_options.hpp>
#include <common_options>
#include <parameters>
#include <CUDA_graph_creator>
#include <colors>
#include <cuda_profiler_api.h>
typedef int mytype;


//-------------------------------
int main (int argc, char* argv[])
//-------------------------------
{
  clock_t start, end;

  start = clock();

  boost::program_options::options_description desc;
  common_options my_common_options (desc);
  my_common_options.add_sequencer_options (desc);
  // Options::addGeometryOptions (desc);
  //Options::addMaterialOptions (desc);
  my_common_options.add_input_options (desc);
  //  Options::addGraphCreationOptions (desc);
  my_common_options.add_output_options (desc, output_format::Root);
  my_common_options.add_graph_options<data_type1> (desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  /////////////////
  // build graph //
  /////////////////

  start = clock();

  std::cout << red << "-------------------" << reset;
  std::cout << red << "Build Graphs on GPU" << reset;
  std::cout << red << "-------------------" << reset;

  mytype *h_i, *d_i, *h_o, *d_o;
  int dszp = (THREADS_PER_BLOCK)*sizeof(mytype);
  int nb = 600;

  h_i = (mytype *)malloc(nb*dszp);
  h_o = (mytype *)malloc(nb*dszp);
  cudaMalloc(&d_i, nb*dszp);
  cudaMalloc(&d_o, nb*dszp);
  for (int i = 0 ; i < nb*THREADS_PER_BLOCK; i++){
    h_i[i] = 1;
    h_o[i] = 0;}
  cudaMemset(d_o, 0, nb*dszp);
  cudaMemcpy(d_i, h_i, nb*dszp, cudaMemcpyHostToDevice);
//  prescan<<<512,THREADS_PER_BLOCK, 2*dszp>>>(d_o, d_i, THREADS_PER_BLOCK);
  clock_t start_scan, end_scan;
  start_scan = clock();
  int *d_sums, *d_sums_cum, *d_rest;
  cudaMalloc(&d_sums, nb*sizeof(int));
  cudaMalloc(&d_sums_cum, nb*sizeof(int));
  cudaMalloc(&d_rest, nb*sizeof(int));
  prescan_large<<<nb,THREADS_PER_BLOCK,4*dszp>>> (d_o, d_i, THREADS_PER_BLOCK, d_sums);
  cudaDeviceSynchronize();
  prescan_large<<<2,THREADS_PER_BLOCK,4*dszp>>> (d_sums_cum, d_sums, THREADS_PER_BLOCK, d_rest);
  cudaDeviceSynchronize();
  std::vector<int> rest (3);
  cudaMemcpy (rest.data(), d_rest, 3*sizeof(int), cudaMemcpyDeviceToHost);
  std::cout << "rest = " << rest[0] << " " << rest[1] << " " << rest[2] << std::endl;

  add<<<nb,THREADS_PER_BLOCK>>> (d_o, THREADS_PER_BLOCK, d_sums_cum);
//  cudaDeviceSynchronize();
//  prescan_large<<<2,THREADS_PER_BLOCK,4*dszp>>> (d_sums, d_sums, THREADS_PER_BLOCK)
// add result of last prescan to each elements -> nb threads = nb coordianates of d_o
  end_scan = clock ();
  std::cout << blue << "scan cpu time : " << (long double)(end_scan-start_scan)/CLOCKS_PER_SEC << std::endl;
  cudaMemcpy (h_o, d_o, nb*dszp, cudaMemcpyDeviceToHost);
  mytype psum = 0;
  for (int i =1; i < 2*THREADS_PER_BLOCK; i++){
    psum += h_i[i-1];
    if (psum != h_o[i]) {printf("mismatch at %d, was: %d, should be: %d\n", i, h_o[i], psum); return 1;}
    }
    for (int i=0; i<=10; i++)
      std::cout << h_i[i] << " " << h_o[i] << std::endl;
    std::cout << "-----------\n";
    for (int i=THREADS_PER_BLOCK-10; i<=THREADS_PER_BLOCK+10; i++)
      std::cout << h_i[i] << " " << h_o[i] << std::endl;
    std::cout << "-----------\n";
    for (int i=2*THREADS_PER_BLOCK-10; i<=2*THREADS_PER_BLOCK+10; i++)
      std::cout << h_i[i] << " " << h_o[i] << std::endl;
    std::cout << "-----------\n";
    for (int i=THREADS_PER_BLOCK*THREADS_PER_BLOCK-10; i<=THREADS_PER_BLOCK*THREADS_PER_BLOCK+10; i++)
      std::cout << h_i[i] << " " << h_o[i] << " " << std::endl;
    std::cout << "-----------\n";
    for (int i=nb*THREADS_PER_BLOCK-10; i<nb*THREADS_PER_BLOCK; i++)
      std::cout << h_i[i] << " " << h_o[i] << std::endl;
  print<<<1,1>>> (d_sums, nb);
  cudaDeviceSynchronize();
  std::cout << std::endl;
  print<<<1,1>>> (d_sums_cum, nb);
  cudaDeviceSynchronize();

  CUDA_graph_creator<data_type1> my_graph (vm);

  end = clock();
  std::cout << "graph build cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
  std::cout << "end read file" << std::endl;
  int time = (long double)(end-start)/CLOCKS_PER_SEC;
  int min = time / 60;
  int sec = time - 60 * min;
  std::cout << green << "graph build cpu time : " << min << "'" << sec << "\"" << reset;

  return 0;
};
