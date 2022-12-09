#ifndef __hit_hpp
#include "hit.hpp"
#endif

//-----------------------------------
template <class T>
hit<T>::hit (std::string csv_content)
//-----------------------------------
{
  std::stringstream ss (csv_content);
  std::vector<std::string> column_id;
  std::string line;
  char delim = ',';
  for (;getline (ss, line, delim);)
      column_id.push_back (line);

  std::istringstream (column_id[0]) >> _hit_id;
  std::istringstream (column_id[1]) >> _x;
  std::istringstream (column_id[2]) >> _y;
  std::istringstream (column_id[3]) >> _z;
  std::istringstream (column_id[6]) >> _particle_id;
  std::istringstream (column_id[28]) >> _ID;


/*
  string file_info = "result.hits.txt";
  ifstream file (filename.c_str(), ios::in);
  assert (!file.fail());
  string ext = ".s+";

  // get nb lines & columns of hits file
  system (("cat " + filename + " | wc -l > " + file_info).c_str());
  system (("awk -F ',' '{print NF; exit}' " + filename + " >> " + file_info).c_str());

  ifstream info (file_info.c_str(), ios::in);
  assert (!info.fail());
  int nb_lines, nb_columns;
  info >> nb_lines;
  info >> nb_columns;
  info.close ();

  string content;
  file >> content;
  cout << content << endl;
  stringstream ss (content);
  vector<string> column_id;
  string line;
  char delim = ',';
  for (;getline (ss, line, delim);)
      column_id.push_back (line);
    //}
  for (int i=0; i<nb_columns; i++)
    cout << column_id[i] << endl;
  cout << endl;

  file.close();
//  cout << input;
*/
}


//-----------------------------------------------------------------------------------------------------------------------------------
template <class T>
hit<T>::hit(const uint64_t& hit_id_, const T& x_, const T& y_, const T& z_, const uint64_t& particle_id_, const uint64_t& module_ID_)
//-----------------------------------------------------------------------------------------------------------------------------------
{
  _hit_id = hit_id_;
  _x = x_;
  _y = y_;
  _z = z_;
  _particle_id = particle_id_;
  _ID = module_ID_;
}


//-----------------------------------------
template <class T>
void hit<T>::save_csv (std::ofstream& file)
//-----------------------------------------
{
  std::string delim = ",";
  file << _hit_id << delim << _x << delim << _y << delim << _z << delim << _particle_id << delim << _ID << std::endl;
}


//-----------------------------------------
template <class T>
bool hit<T>::read_csv (std::ifstream& file)
//-----------------------------------------
{
  std::string content;
  file >> content;
  if (file.eof()) return true;
  (*this) = hit (content);

  return false; // not the eof
}

/*
  struct Config {
    /// Where to read input files from.
    std::string inputDir;
    /// Output hits collection.
    std::string outputgeoHits;
    std::string outputPIDHits;
  };
Options::readCsvHitReaderConfig_athenaDataCsv_graphCreation (vm);           CsvHitReader_athenadataCsv_graphCreation.cpp
m_eventsRange (determineEventFilesRange(cfg.inputDir, "truth.csv")),        RootReader.cpp
determineEventFilesRange(cfg.inputDir, "truth.csv")                         RootReader.cpp XXXXXXXX / Path.cpp
std::pair<size_t, size_t> ActsExamples::determineEventFilesRange(
    const std::string& dir, const std::string& name) {
  using boost::filesystem::current_path;
  using boost::filesystem::directory_iterator;
  using boost::filesystem::path;

  ACTS_LOCAL_LOGGER(
      Acts::getDefaultLogger("EventFilesRange", Acts::Logging::VERBOSE));

  // ensure directory path is valid
  auto dir_path = dir.empty() ? current_path() : path(dir);
  if (not exists(dir_path)) {
    throw std::runtime_error("'" + dir_path.native() + "' does not exists");
  }
  if (not is_directory(dir_path)) {
    throw std::runtime_error("'" + dir_path.native() + "' is not a directory");
  }

  // invalid default range that allows simple restriction later on
  size_t eventMin = SIZE_MAX;
  size_t eventMax = 0;

  // filter matching event files from the directory listing
  std::string filename;
  std::regex re("^event([0-9]+)-" + name + "$");
  std::cmatch match;

  for (const auto& f : directory_iterator(dir_path)) {
    if ((not exists(f.status())) or (not is_regular_file(f.status()))) {
      continue;
    }
    // keep a copy so the match can refer to the underlying const char*
    filename = f.path().filename().native();
    if (std::regex_match(filename.c_str(), match, re)) {
      ACTS_VERBOSE("Matching file " << filename);

      // first sub_match is the whole string, second should be the event number
      size_t event = 0;
      auto ret = std::from_chars(match[1].first, match[1].second, event);
      if (ret.ptr == match[1].first) {
        throw std::runtime_error(
            "Could not extract event number from filename");
      }
      // enlarge available event range
      eventMin = std::min(eventMin, event);
      eventMax = std::max(eventMax, event);
    }
  }
  ACTS_VERBOSE("Detected event range [" << eventMin << "," << eventMax << "]");

  // should only occur if no files matched and the initial values persisted.
  if (eventMax < eventMin) {
    return std::make_pair(0u, 0u);
  }
  return std::make_pair(eventMin, eventMax + 1);
}

*/
