/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2023,2024 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#include <time.h>
#include <iostream>
#include <string>
#include <sys/stat.h>
#include <boost/program_options.hpp>
#include <common_options>


//===============================
int main (int argc, char* argv[])
//===============================
{
  clock_t start, end;

  boost::program_options::options_description desc;

  common_options my_common_options (desc);

  my_common_options.add_sequencer_options (desc);
  my_common_options.add_input_options (desc);
  my_common_options.add_output_options (desc);
  my_common_options.add_module_map_options (desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty ())
    return EXIT_FAILURE;

  std::string events_path = vm["input-dir"].as<std::string> () + "/";
  std::string log_path = vm["output-dir"].as<std::string> () + "/";

  int restart_step = vm["restart-from"].as<int> ();
  int end_step = vm["end-at"].as<int> ();
  assert (restart_step >= 0 && (!end_step || end_step >= restart_step));

  if (vm["download-from-grid"].as<bool> () && !restart_step) {
    std::string cmd_grid_dir = "rfdir " + vm["grid-input-dir"].as<std::string> () + "/ > grid.files.txt";
    system (cmd_grid_dir.c_str ());
    system ("awk 'NF>1{print $NF}' grid.files.txt > grid.filenames.txt");
    system ("sed -i -e '1,2d' grid.filenames.txt");
    system ("sort -d grid.filenames.txt > grid.files.txt");
    system (("cut -d . -f 1 grid.files.txt > " + events_path + "grid.files.txt").c_str ());
    system ("rm grid.filenames.txt");
  }

  std::ifstream event_files ((events_path + "grid.files.txt").c_str ());
  if (event_files.fail ())
    throw std::invalid_argument ("Cannot open log file grid.filenames.txt");

  int step = 0;
  std::string name;
  for (event_files >> name; !event_files.eof (); event_files >> name) {
    std::string log_dir = log_path + "log." + name;

    if (++step < restart_step && restart_step)
      continue;

    std::cout << "processing file " << name << std::endl;
    struct stat info;
    if (stat (log_dir.c_str (), &info) != 0) {
      system (("mkdir " + log_dir).c_str ());
      std::string cmd_grid_cp = "rfcp " + vm["grid-input-dir"].as<std::string> () + "/" + name + ".tar " + log_dir;
      system (cmd_grid_cp.c_str ());
      std::string cmd_untar = "tar xvf " + log_dir + "/" + name + ".tar" + " -C " + log_dir;
      system (cmd_untar.c_str ());
      std::string cmd_rm = "rm " + log_dir + "/" + name + ".tar";
      system (cmd_rm.c_str ());
    }

    std::string cmd_sbatch = "sbatch -o " + log_dir + "/ModuleMapCreator.mpi.log " +
                             "slurm/ModuleMapCreator.scheduler.slurm " + log_dir + " " + log_dir + "/" + name +
                             "_geo " + log_dir + " " + name;
    system (cmd_sbatch.c_str ());
    std::cout << "job submission: " << cmd_sbatch << std::endl;
    if (end_step && step >= end_step)
      break;
  }
}
