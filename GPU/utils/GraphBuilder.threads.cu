/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2025 COLLARD Christophe
 * Laboratoire des 2 Infinis de Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#include <time.h>
#include <iostream>
#include <string>
#include <boost/program_options.hpp>
#include <common_options>
#include <parameters>
#include <module_map_triplet>
#include <graph>
#include <hit>
#include <nodes>
#include <edges>
#include <CUDA_graph_creator>
#include <CUDA_nodes>
#include <colors>
#include <CUDA_error_check>
#include <thread>

//-------------------------------
int main (int argc, char* argv[])
//-------------------------------
{
  clock_t start, end;

  start = clock();

  boost::program_options::options_description desc;
  common_options my_common_options (desc);
  my_common_options.add_hardware_options (desc);
  my_common_options.add_sequencer_options (desc);
  // Options::addGeometryOptions (desc);
  //Options::addMaterialOptions (desc);
  my_common_options.add_input_options (desc);
  //  Options::addGraphCreationOptions (desc);
  my_common_options.add_output_options (desc);
  my_common_options.add_graph_options<data_type1> (desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  /////////////////
  // build graph //
  /////////////////

  start = clock();

  std::cout << red << "-------------------------------------" << reset;
  std::cout << red << "Build Graphs on GPU (multi-threading)" << reset;
  std::cout << red << "-------------------------------------" << reset;

/*
// --test wrapper-----
  int size = 0;
  uint64_t *hit_id, *module_id;
  data_type1 *x, *y, *z;

  std::ifstream file ("1event/event000000001-truth.csv");
  if (file.fail()) throw std::invalid_argument ("Cannot open file 1event/event000000001-truth.csv");
  // delete first line = comments
  std::string content;
  file >> content;
  // store index names
  std::stringstream ssi (content);
  std::vector<std::string> column_id;
  std::string line;
  char delim = ',';
  std::map<std::string,int> index;

  for (int i=0; getline (ssi, line, delim); i++)
      index[line] = i;

  int max_size = 267828;
  hit_id = new uint64_t [max_size];
  module_id = new uint64_t [max_size];
  x = new data_type1 [max_size];
  y = new data_type1 [max_size];
  z = new data_type1 [max_size];

  for (bool eof = false; !eof;)
    { hit<data_type1> ht;
      eof = ht.read_csv (index, file);
      if (eof) break;
      hit_id[size] = ht.hit_id();
      module_id[size] = ht.module_ID();
      x[size] = ht.x();
      y[size] = ht.y();
      z[size] = ht.z();
      size++;
      assert (size <= max_size);
    }
  file.close();
  std::cout << "nb_hits = " << size << std::endl;
  assert (size==max_size);
  int max_events = 1;
  CUDA_graph_creator<data_type1> my_graph_interactive (vm, false);
  std::cout << yellow << "nb events = " << my_graph_interactive.nb_events() << reset;
  CUDA_nodes<data_type1> nodes_interactive;
  CUDA_edges<data_type1> edges_interactive;
  my_graph_interactive.build (nodes_interactive, edges_interactive, "000000001", hit_id, module_id, x, y, z, size);
  std::cout << "nb nodes = " << nodes_interactive.nb_nodes() << std::endl;
  std::cout << "nb edges = " << edges_interactive.nb_edges() << std::endl;
  std::cout << "print vector on CPU" << std::endl;
  for (int i=50; i<60; i++)
    std::cout << module_id[i] << " ";
  std::cout << std::endl;
  my_graph_interactive.save (nodes_interactive, edges_interactive, "000000001");
  cudaDeviceSynchronize();
// --test wrapper-end----
*/

  std::string event_filename_pattern = vm["input-filename-pattern"].as<std::string>();
  std::string events_dir = vm["input-dir"].as<std::string>() + "/";

  //------------------------
  // read Module Map Triplet
  //------------------------

  std::string module_map_dir = vm["input-module-map"].template as<std::string>();
  if (module_map_dir.empty())
    throw std::invalid_argument ("Missing Module Map");

  module_map_triplet<data_type2> module_map_triplet;
  module_map_triplet.read_TTree(module_map_dir.c_str());
  if (!module_map_triplet)
    throw std::runtime_error("Cannot retrieve ModuleMap from " + module_map_dir);

  //------------------------------
  // log all hits events filenames
  //------------------------------

  std::string log_hits_filenames = "events-hits.txt";
  std::string cmd_hits = "ls " + events_dir + "|grep " + event_filename_pattern + " |grep hits.* > " + log_hits_filenames;
  system(cmd_hits.c_str());
  cmd_hits = "ls " + events_dir + "|grep " +  event_filename_pattern + " |grep truth.* >> " + log_hits_filenames;
  system(cmd_hits.c_str());

  //---------------------------------------
  // open files containing events filenames
  //---------------------------------------

  std::ifstream h_file(log_hits_filenames);
  if (h_file.fail())
    throw std::invalid_argument("Cannot open file " + log_hits_filenames);

  int nb_events = 4;
  std::string hits_filename [nb_events];
  for (int i=0; !h_file.eof() && i<nb_events; i++)
    h_file >> hits_filename[i];

std::cout << "filename = " << hits_filename << std::endl;

//  CUDA_graph_creator<data_type1> my_graph (vm);
//  CUDA_graph_creator<data_type1,data_type2> my_graph (vm);
  nodes<data_type1> *graph_nodes = new nodes<data_type1> [nb_events];
  edges<data_type1> *graph_edges = new edges<data_type1> [nb_events];

  CUDA_nodes<data_type1> node [nb_events];
  CUDA_edges<data_type1> edge [nb_events];

  CUDA_graph_creator<data_type1,data_type2> graph1, graph2, graph3, graph4;
//  std::vector<std::thread> threads;

  //------------------------
  // read events in parallel
  //------------------------

//  for(int i=0; i<4; i++)
//    threads.push_back(std::thread (
//      // 1st thread on GPU 0
//      std::thread event1([&](){
//      std::string event_id = extract_event_id (hits_filename[0], event_filename_pattern);
//      std::cout << green << "event ID = " << event_id << reset;
//      int device = 0;
//      graph1.init (vm, device, module_map_triplet, event_id, hits_filename[0]);
//    });
//));

  // 1st thread on GPU 0
//  std::string event_id = extract_event_id (hits_filename[0], event_filename_pattern);
//  std::cout << green << "event ID = " << event_id << reset;
//  int device = 0;
  std::vector<CUDA_graph_creator<data_type1,data_type2>> graphs (nb_events);
  std::vector<std::thread> events;
  int device = 0;

  std::string event_id = extract_event_id (hits_filename[0], event_filename_pattern);
  events.push_back(
    std::thread (&CUDA_graph_creator<data_type1,data_type2>::init, &(graphs[0]),
                 std::ref(vm), device, std::ref(module_map_triplet), event_id, std::ref(hits_filename[0])));

//  events.push_back(
//  std::thread ([&](){
//    std::string event_id = extract_event_id (hits_filename[0], event_filename_pattern);
//    graphs[0].init (vm, device, module_map_triplet, event_id, hits_filename[0]);
//  }));

  // 1st thread on GPU 1
  std::thread event2([&](){
    std::string event_id = extract_event_id (hits_filename[1], event_filename_pattern);
    std::cout << green << "event ID = " << event_id << reset;
    graphs[1].init (vm, device, module_map_triplet, event_id, hits_filename[1]);
  });

  // 2nd thread on GPU 0

  std::thread event3([&](){
    std::string event_id = extract_event_id (hits_filename[2], event_filename_pattern);
    std::cout << green << "event ID = " << event_id << reset;
    graphs[2].init (vm, device, module_map_triplet, event_id, hits_filename[2]);
  });

  // 2nd thread on GPU 1
  std::thread event4([&](){
    std::string event_id = extract_event_id (hits_filename[3], event_filename_pattern);
    std::cout << green << "event ID = " << event_id << reset;
    graphs[3].init (vm, device, module_map_triplet, event_id, hits_filename[3]);
  });

//  event1.join();
  events[0].join();
  event2.join();
  event3.join();
  event4.join();

  //-----------------------------------
  // run graph construction in parallel
  //-----------------------------------

  clock_t start_dev, end_dev, cpu_gpu_time;
  cpu_gpu_time = 0;
  cudaDeviceSynchronize();
  start_dev = clock ();

  for (int i=0; i<nb_events; i++)
    graphs[i].build (node[i], edge[i], 0);

//  std::thread event1_run([&](){
//    cudaSetDevice(graph1.device());
//    graph1.build (node[0], edge[0], 0);
//  });

//  std::thread event2_run([&](){
//    cudaSetDevice(graph2.device());
//    graph2.build (node[1], edge[1], 0);
//  });


//  std::thread event3_run([&](){
//    cudaSetDevice(graph3.device());
//    graph3.build (node[2], edge[2], 0);
//  });
//  event3_run.detach();

//  std::thread event4_run([&](){
//    cudaSetDevice(graph4.device());
//    graph4.build (node[3], edge[3], 0);
//  });


//  event1_run.join();
//  event2_run.join();
//  event3_run.join();
//  event4_run.join();
  // wait until all threads complete their computation
//  threads.join_all();

  cudaDeviceSynchronize();
  end_dev = clock();
  std::cout << yellow << "average cpu/gpu time = " << (long double) (end_dev - start_dev) / CLOCKS_PER_SEC / nb_events << reset;
  std::cout << green << "full cpu/gpu time = " << (long double) (end_dev - start_dev) / CLOCKS_PER_SEC << reset;

//  for (int i=0; i<my_graph.nb_events(); i++) {
//    std::thread event_thread (&CUDA_graph_creator<data_type1,data_type2>::build, &my_graph, node[i], edge[i], i);
//    std::thread event_threads ([&](){
//      multithreadlist.for_each([](auto&& data){ show(data); })
//    });
//    my_graph.build (node[i], edge[i], i);
//  }


/*
//my_graph.build (nodes_interactive[0], edges_interactive[0], 0, hit_id, module_id, x, y, z, size, 512); /// delete this line after debug
  std::cout << yellow << "NB EVENTS = " << my_graph.nb_events() << reset;
  for (int i=0; i<1; i++){ //my_graph.nb_events(); i++) {
    std::cout << "saving event ID " << my_graph.eventID()[i] << std::endl;
    node[i].DeviceToHost (graph_nodes[i]);
    edge[i].DeviceToHost (graph_edges[i]);
    graph<data_type1> G (graph_nodes[i], graph_edges[i]);
    G.save_csv (my_graph.eventID()[i], vm["output-dir"].as<std::string>(), false);
  }
*/

  delete [] graph_nodes;
  delete [] graph_edges;

  end = clock();
  std::cout << "graph build cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
  std::cout << "end read file" << std::endl;
  int time = (long double)(end-start)/CLOCKS_PER_SEC;
  int min = time / 60;
  int sec = time - 60 * min;
  std::cout << green << "graph build cpu time : " << min << "'" << sec << "\"" << reset;

  return 0;
};
