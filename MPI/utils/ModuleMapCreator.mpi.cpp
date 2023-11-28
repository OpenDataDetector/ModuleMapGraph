/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include <mpi.h>
#include <send>
#include <receive>

#include <time.h>
#include <iostream>
#include <string>
#include <boost/program_options.hpp>
#include <common_options>
#include <hits>
#include <TTree_hits>
#include <particles>
#include <TTree_particles>
#include <module_map_triplet>
#include <colors>
#include <parameters>


//------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
int master_jobs_distribution (const boost::program_options::variables_map& vm, const int& nb_threads, const std::string& hits_filenames, const std::string& particles_filenames)
//------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  std::string events_path = vm["input-dir"].as<std::string>() + "/";

  // log all particles events filenames
  std::string cmd_particles = "ls " + events_path + "|grep event |grep particles > " + particles_filenames;
  system (cmd_particles.c_str());

  // log all hits events filenames
  std::string cmd_hits = "ls " + events_path + "|grep event |grep hits > " + hits_filenames;
  system (cmd_hits.c_str());
  cmd_hits = "ls " + events_path + "|grep event |grep truth >> " + hits_filenames;
  system (cmd_hits.c_str());

  // get nb of events
  std::string cmd_info = "wc -l " + particles_filenames + " " + hits_filenames + " > log.info";
  system (cmd_info.c_str());
  std::ifstream info_file ("log.info");
  if (info_file.fail()) throw std::invalid_argument ("Cannot open log file log.info");
  int nb_hits, nb_particles;
  info_file >> nb_particles;
  std::cout << "nb of particles files: " << nb_particles << std::endl;
  std::string filename;
  info_file >> filename;
  info_file >> nb_hits;
  std::cout << "nb of hits files: " << nb_hits << std::endl;
  info_file.close ();
  assert (nb_hits == nb_particles);

  return nb_hits / (nb_threads-1);
}

//------------------------------------------------------------------------------------------------------------
void master_module_map_reconstruction (const boost::program_options::variables_map& vm, const int& nb_threads)
//------------------------------------------------------------------------------------------------------------
{
  module_map_triplet<data_type1, data_type2> FullModuleMap;

  for (int thread=1; thread<nb_threads; thread++) {
    std::cout << "thread = " << thread << std::endl;
    module_map_triplet<data_type1, data_type2> PartialModuleMap;
    receive (PartialModuleMap, thread, thread);
    FullModuleMap.merge (PartialModuleMap);
  }

  FullModuleMap.save_TTree (vm["output-module-map"].as<std::string>());
  FullModuleMap.save_txt (vm["output-module-map"].as<std::string>());
}

//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
void slaves_compute_partial_mmodule_map (boost::program_options::variables_map& vm, const int& nb_threads, const int& my_rank, const int& nb_events, const std::string& hits_filenames, const std::string& particles_filenames)
//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  std::string cmd_parse_files;
  if (my_rank == nb_threads-1)
      cmd_parse_files = "sed -n '" + std::to_string ((my_rank-1) * nb_events + 1) + ",$ "  + "p' ";
    else
      cmd_parse_files = "sed -n '" + std::to_string ((my_rank-1) * nb_events + 1) + "," + std::to_string (my_rank * nb_events) + "p' ";
    system ((cmd_parse_files + hits_filenames + " > " + hits_filenames + "." + std::to_string (my_rank)).c_str());
    system ((cmd_parse_files + particles_filenames + " > " + particles_filenames + "." + std::to_string (my_rank)).c_str());
    module_map_triplet<data_type1,data_type2> my_module_map (vm, hits_filenames + "." + std::to_string (my_rank), particles_filenames + "." + std::to_string (my_rank));
    // temporary save partial Module Map
    std::cout << "saving MM for thread # " << my_rank << std::endl;
    std::string MM_name = vm["output-module-map"].as<std::string>() + std::to_string(my_rank);
    my_module_map.save_TTree (MM_name);
    send (my_module_map, 0, my_rank);
}

//-------------------------------
int main (int argc, char* argv[])
//-------------------------------
{
  MPI::Init (argc, argv);
  int nb_threads = MPI::COMM_WORLD.Get_size();
  int my_rank = MPI::COMM_WORLD.Get_rank();
  std::cout << "Process # " << my_rank << std::endl;

  clock_t start, end;
  int nb_events = 0;
  std::string hits_filenames = "events-hits.txt";
  std::string particles_filenames = "events-particles.txt";

  boost::program_options::options_description desc;

  common_options my_common_options (desc);

  my_common_options.add_sequencer_options (desc);
  // Options::addGeometryOptions (desc);
  //Options::addMaterialOptions (desc);
  my_common_options.add_input_options (desc);
  //  Options::addGraphCreationOptions (desc);
  my_common_options.add_output_options (desc, output_format::Root);
  my_common_options.add_graph_options<data_type1> (desc);

  //  my_common_options.read_sequencer_config (vm)

  // detector.addOptions(desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  if (!my_rank) {
    start = clock();
    std::cout << "nb threads = " << nb_threads << std::endl;
    nb_events = master_jobs_distribution (vm, nb_threads, hits_filenames, particles_filenames);
  }

  MPI::COMM_WORLD.Bcast (&nb_events, 1, MPI::INT, 0);

  if (my_rank) {
   slaves_compute_partial_mmodule_map (vm, nb_threads, my_rank, nb_events, hits_filenames, particles_filenames); 
  }

  if (!my_rank) {
    master_module_map_reconstruction (vm, nb_threads);
/*
    module_map_triplet<data_type1, data_type2> RebuiltModuleMap1, RebuiltModuleMap2;

    receive (RebuiltModuleMap1, 1, 1);
    receive (RebuiltModuleMap2, 2, 2);

    module_map_triplet<data_type1, data_type2> MM1;
    MM1.read_TTree ("ref/ModuleMap.root1");
    module_map_triplet<data_type1, data_type2> MM;
    MM.read_TTree ("ModuleMap.root1");
    assert (MM == MM1);
    std::cout << "size = " << RebuiltModuleMap1.size() << " " << MM1.size() << std::endl;
    assert (RebuiltModuleMap1 == MM1);

    module_map_triplet<data_type1, data_type2> MM2;
    MM2.read_TTree ("ref/ModuleMap.root2");
    module_map_triplet<data_type1, data_type2> MM_;
    MM_.read_TTree ("ModuleMap.root2");
//    MM_.merge (MM1);
    assert (MM_==MM2);
    assert (RebuiltModuleMap2 == MM2);
    module_map_triplet<data_type1, data_type2> ModuleMap;
    ModuleMap.merge(RebuiltModuleMap1);
    assert (ModuleMap == MM1);
    ModuleMap.merge(RebuiltModuleMap2);
    module_map_triplet<data_type1, data_type2> MMap;
    ModuleMap.save_TTree ("ModuleMap.root");
    MMap.read_TTree ("ref/ModuleMap.root");
    assert (ModuleMap == MMap);
    */
    end = clock();
    std::cout << "module map build cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
    int time = (long double)(end-start)/CLOCKS_PER_SEC;
    int min = time / 60;
    int sec = time - 60 * min;
    std::cout << green << "module map build cpu time : " << min << "'" << sec << "\"" << reset;
  }


  MPI::Finalize ();
}
