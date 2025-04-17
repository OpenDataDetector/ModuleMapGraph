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

/*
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
*/

//------------------------------------------------
std::vector<int> tracks::operator [] (int i) const
//------------------------------------------------
{
  assert (i>=0 && i< _nb_tracks);

  return _particleID_track.find (_position_particleID.find(i)->second) -> second;
}

//-------------------
void tracks::build ()
//-------------------
{
  int step=0;
  uint64_t old_module = 0;
  std::cout << "table size = " << _particleID_EdgeIndices.size() << std::endl;
  for (std::_Rb_tree_iterator<std::pair<const uint64_t, std::vector<int>>> it = _particleID_EdgeIndices.begin(); it != _particleID_EdgeIndices.end();it++) {
    uint64_t module = it->first;
    if (module != old_module) {
      old_module = module;
      step++;
//      if (step > 12220 && step <12230) std::cout << green << "module = " <<  module << reset;
      if (step > 12200 && step <12230) std::cout << green << "module = " <<  module << " step = " << step << reset;
    }
    if (module == 6080010723) std::cout << green << "PARTICLE FOUND !!!!!!!!!!!!!!!! step:" << step << reset;
  }

  step = 0;
  for (std::_Rb_tree_iterator<std::pair<const uint64_t, std::vector<int>>> it = _particleID_EdgeIndices.begin(); it != _particleID_EdgeIndices.end();) {
    uint64_t module = it->first;
    step++;
//    if (step > 12220 && step <12230) std::cout << red << "module = " << module << reset;
    if (step > 12200 && step <12230) std::cout << red << "module = " << module << " step = " << step << reset;
    if (module == 6080010723) std::cout << red << "PARTICLE FOUND !!!!!!!!!!!!!!!!" << reset;
    std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, std::vector<int>>>, std::_Rb_tree_iterator<std::pair<const uint64_t, std::vector<int>>>> edges = _particleID_EdgeIndices.equal_range (module);
    std::vector<int> edge_input, edge_output;
    int nb=0;
    for (std::_Rb_tree_iterator<std::pair<const uint64_t, std::vector<int>>> edge = edges.first; edge != edges.second; edge++) {
      edge_input.push_back (edge->second[0]);
      edge_output.push_back (edge->second[1]);
      it++;
      nb++;
    }
    bool first_edge = true;
    int nb_first = 0;
    std::vector<int> track;
    for (int k=0; k<nb; k++, first_edge=true) {
      for (int l=0; l<nb && first_edge; l++)
        if (edge_input[k] == edge_output[l]) first_edge = false;
      if (first_edge) {
        track.push_back (edge_input[k]);
        track.push_back (edge_output[k]);
        nb_first++;
//          std::cout << yellow << edge_input[k] << " " << edge_output[k] << reset;
        }
      }

    int nb_others = nb + nb_first - 1;

    for (int k=track.size()-1; k<nb_others; k++)
      for (int l=0; l<nb_others; l++)
        if (track[k] == edge_input[l]) {
          track.push_back (edge_output[l]);
          break;
        }

    if (nb_first != 1) {
      std::cout << red << "error" << reset;
      std::cout << "module ID = " << module << std::endl;
      std::cout << "nb = " << nb << std::endl;
      for (int k=0; k<nb; k++)
        std::cout << edge_output[k] << " ";
      std::cout << std::endl;
      for (int k=0; k<nb; k++)
        std::cout << edge_input[k] << " ";
      std::cout << std::endl;
      for (int k=0; k<=nb_others; k++)
        std::cout << track[k] << " ";
      std::cout << std::endl;
    }

    if (module == 6080010723) std::cout << blue << "PARTICLE FOUND !!!!!!!!!!!!!!!!" << " / track nb = " << _nb_tracks+1 << reset;
    _particleID_track.insert (std::pair<uint64_t, std::vector<int>> (module, track));
    _position_particleID.insert (std::pair<int, uint64_t> (_nb_tracks, module));
    _particleID_TrackSize.insert (std::pair<uint64_t, int> (module, track.size()));
    _nb_tracks++;
  }

  _TrackSizeSum.push_back(0);
  for (int i=0; i<_nb_tracks; i++)
    _TrackSizeSum.push_back (_particleID_TrackSize.find (_position_particleID.find(i)->second) -> second + _TrackSizeSum[i]);
}

//--------------------------------------------------------------
std::ostream& operator << (std::ostream& s, const tracks& trcks)
//--------------------------------------------------------------
{
//  std::cout << red << trcks._particleID_EdgeIndices.size() << reset;
int i = 0;
//  for (std::pair<uint64_t, std::vector<int>>::iteratormodule_doublet<T>> ModuleDoublet : _module_map_doublet) {
  for (std::pair<uint64_t, std::vector<int>> it : trcks._particleID_EdgeIndices)
    s << i++ << ": " << it.first << ", " << (it.second)[0] << ", " << (it.second)[1] << std::endl;
  s << red << trcks._particleID_EdgeIndices.size() << reset;

  return s;
}

//--------------------------------------------------------------------------
void tracks::read_csv (const std::string& path, const std::string& filename)
//--------------------------------------------------------------------------
{
  std::ifstream file (path + "/" + filename);
  if (file.fail()) throw std::invalid_argument ("Cannot open file " + path + filename);

  // delete first line = comments
  std::string content;
  file >> content;
  std::cout << content << std::endl;

  // store index names
  std::stringstream ssi (content);
  std::vector<std::string> column_id;
  std::string line;
  char delim = ',';
  std::map<std::string,int> index;
  for (int i=0; getline (ssi, line, delim); i++)
      index[line] = i;

  file >> content;

  for (bool eof = false; !file.eof(); file>>content) {
    //hit<T> ht;
    //eof = ht.read_csv (index, file);

//    std::cout << content << std::endl;
    eof = (file.eof());
    std::stringstream ss (content);
    std::vector<std::string> column_id;
    std::string line;
    for (;getline (ss, line, delim);)
      column_id.push_back (line);

//    std::cout << column_id[index.find("track_particle_id")->second] << " ";
//    std::cout << column_id[index.find("track_edges_src")->second] << " ";
//    std::cout << column_id[index.find("track_particle_id")->second] << std::endl;

    std::vector<int> edge (2);
    uint64_t particle_id;
    std::string split_edge;
    std::istringstream (column_id[index.find("track_edges_src")->second]) >> edge[0];
    std::istringstream (column_id[index.find("track_edges_dst")->second]) >> edge[1];
    std::istringstream (column_id[index.find("track_particle_id")->second]) >> particle_id;
    std::istringstream (column_id[index.find("track_redundant_split_edges")->second]) >> split_edge;
    
//    std::cout << edge[0] << ", " << edge[1] << ", " << particle_id << std::endl;
if (particle_id == 6080010723) std::cout << cyan << "PARTICLE FOUND !!!!!!!!!!!!!!!!" << reset;
    if (split_edge == "False")
      _particleID_EdgeIndices.insert (std::pair<uint64_t, std::vector<int>> (particle_id, edge));
//    std::cout << red << _particleID_EdgeIndices.size() << reset;
  }

  file.close();
}
