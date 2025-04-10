/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2025 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#include "tracks.hpp"

//--------------------------------------------------------------
template <class T>
tracks<T>::tracks (boost::program_options::variables_map& po_vm)
//--------------------------------------------------------------
{
  _events_dir = po_vm["input-dir"].as<std::string>() + "/";
  _output_dir = po_vm["output-dir"].as<std::string>();

  std::string event_filename_pattern = po_vm["input-filename-pattern"].as<std::string>();
  // log all hits events filenames
  std::string log_track_filenames = "tracks.txt";
  std::string cmd_tracks = "ls " + _events_dir + "|grep " + event_filename_pattern + " > " + log_track_filenames;
  system(cmd_tracks.c_str());

  // open files containing events filenames
  std::ifstream t_file(log_track_filenames);
  if (t_file.fail())
    throw std::invalid_argument("Cannot open file " + log_track_filenames);

  std::string track_filename;

  std::string log_nb_events = "events_nb.txt";
  std::string cmd_nb_events = "wc -l " + log_track_filenames + " > " + log_nb_events;
  system (cmd_nb_events.c_str());
  std::ifstream e_file (log_nb_events);
  e_file >> _nb_events;
  std::cout << red << "nb events = " << _nb_events << reset;
  e_file.close();

//  read_events (t_file, event_filename_pattern);
}

//-----------------------------------------------------------------------------
template <class T>
void tracks<T>::read_csv (const std::string& path, const std::string& filename)
//-----------------------------------------------------------------------------
{
  std::ifstream file (path + filename);
  if (file.fail()) throw std::invalid_argument ("Cannot open file " + path + filename);

  // delete first line = comments
  std::string content;
  file >> content;
  std::cout << centent << std::endl;

  // store index names
  std::stringstream ssi (content);
  std::vector<std::string> column_id;
  std::string line;
  char delim = ',';
  std::map<std::string,int> index;
  for (int i=0; getline (ssi, line, delim); i++)
      index[line] = i;

  for (bool eof = false; !eof;)
    { hit<T> ht;
      eof = ht.read_csv (index, file);
      

      file >> content;
      std::stringstream ss (content);
      std::vector<std::string> column_id;
      std::string line;
      for (;getline (ss, line, delim);)
          column_id.push_back (line);
    
        //          track_edges_src,track_edges_dst,track_particle_id
          std::vector<int> edge (2);
          uint64_t particle_id;
          std::istringstream (column_id[index.find("track_edges_src")->second]) >> edge[0];
          std::istringstream (column_id[index.find("track_edges_dst")->second]) >> edge[1];
          std::istringstream (column_id[index.find("track_particle_id")->second]) >> particle_id;
          std::cout << edge[0] << ", " << edge[1] << ", " << particle_id << std::endl;
    

      //_HitsMap.insert (std::pair<uint64_t, hit<T>> (ht.module_ID(), ht));
///        { _HitsMap.insert (std::pair<uint64_t, hit<T>> (ht.hit_id(), ht));
//          _TTreeHits.push_back (ht);
//      _size++;
//          _moduleID_TTreeHits_map.insert (std::pair<uint64_t, int> (_TTreeHits.module_ID(), _size));
//          _particleID_TTreeHits_map.insert (std::pair<uint64_t, int> (_TTreeHits.particle_ID(), _size));
    }

  file.close();
}
