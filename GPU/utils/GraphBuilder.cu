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

__global__ void print (int* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
}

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
  int dszp = (DSIZE)*sizeof(mytype);

  h_i = (mytype *)malloc(600*dszp);
  h_o = (mytype *)malloc(600*dszp);
  cudaMalloc(&d_i, 600*dszp);
  cudaMalloc(&d_o, 600*dszp);
  for (int i = 0 ; i < 600*DSIZE; i++){
    h_i[i] = i;
    h_o[i] = 0;}
  cudaMemset(d_o, 0, 600*dszp);
  cudaMemcpy(d_i, h_i, 600*dszp, cudaMemcpyHostToDevice);
//  prescan<<<512,DSIZE, 2*dszp>>>(d_o, d_i, DSIZE);
  clock_t start_scan, end_scan;
  start_scan = clock();
  int *d_sums, *d_sums_cum, *d_rest;
  cudaMalloc(&d_sums, 600*sizeof(int));
  cudaMalloc(&d_sums_cum, 600*sizeof(int));
  cudaMalloc(&d_rest, 600*sizeof(int));
  prescan_large<<<600,DSIZE,4*dszp>>> (d_o, d_i, DSIZE, d_sums);
  cudaDeviceSynchronize();
  prescan_large<<<2,DSIZE,4*dszp>>> (d_sums_cum, d_sums, DSIZE, d_rest);
  cudaDeviceSynchronize();
  add<<<600,DSIZE>>> (d_o, DSIZE, d_sums_cum);
//  cudaDeviceSynchronize();
//  prescan_large<<<2,DSIZE,4*dszp>>> (d_sums, d_sums, DSIZE)
// add result of last prescan to each elements -> nb threads = nb coordianates of d_o
  end_scan = clock ();
  std::cout << blue << "scan cpu time : " << (long double)(end_scan-start_scan)/CLOCKS_PER_SEC << std::endl;
  cudaMemcpy (h_o, d_o, 600*dszp, cudaMemcpyDeviceToHost);
  mytype psum = 0;
  for (int i =1; i < 2*DSIZE; i++){
    psum += h_i[i-1];
    if (psum != h_o[i]) {printf("mismatch at %d, was: %d, should be: %d\n", i, h_o[i], psum); return 1;}
    }
    for (int i=0; i<=10; i++)
      std::cout << h_i[i] << " " << h_o[i] << std::endl;
    std::cout << "-----------\n";
    for (int i=DSIZE-10; i<=DSIZE+10; i++)
      std::cout << h_i[i] << " " << h_o[i] << std::endl;
    std::cout << "-----------\n";
    for (int i=2*DSIZE-10; i<=2*DSIZE+10; i++)
      std::cout << h_i[i] << " " << h_o[i] << std::endl;
    std::cout << "-----------\n";
    for (int i=DSIZE*DSIZE-10; i<=DSIZE*DSIZE+10; i++)
      std::cout << h_i[i] << " " << h_o[i] << " " << std::endl;
    std::cout << "-----------\n";
    for (int i=600*DSIZE-10; i<600*DSIZE; i++)
      std::cout << h_i[i] << " " << h_o[i] << std::endl;
  print<<<1,1>>> (d_sums, 600);
  cudaDeviceSynchronize();
  std::cout << std::endl;
  print<<<1,1>>> (d_sums_cum, 600);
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
