#ifndef __cplusplus
#error Must use C++ for the type abaqus single crystal
#endif

#ifndef __iostream
#include <iostream>
#endif

#ifndef __fstream
#include <fstream>
#endif

#ifndef __string_h
#include <string.h>
#endif

#ifndef __fstream
#include <fstream>
#endif

#ifndef __stdlib_h
#include <stdlib.h>
#endif

#ifndef __tools_hpp
#include "tools.hpp"
#endif

#ifndef __vectors_hpp
#include "MOL++/vectors.hpp"
#endif

#ifndef __matrix_hpp
#include "MOL++/matrix.hpp"
#endif

using namespace std;

int main ()
{
  int n = 1;
  if ((n++) == 2) cout << "add before test" << endl;
  n = 1;
  if ((++n) == 2) cout << "add after test" << endl;
  cout << n << endl;
 exit(0);
  string path = "/sps/l2it/CommonData/event_data/ITk_ttbar_pu200_ghost/bunches/";
  string outputdir = "/sps/l2it/collard/ACTS/events.files/";
  string dirlist = outputdir + "dir_list.txt";

  // save all the directory names in a text file
  system (("ls " + path + " > " + dirlist).c_str());

  // count the number of lines of text file
  system (("cat " + dirlist + " | wc -l > result.txt").c_str());

  // read nb of directories in text file
  ifstream ndir ("result.txt", ios::in);
  int nb_dir = read_value<int> (ndir);
  cout << "nb dir = " << nb_dir << endl;
  ndir.close();

  // read directory names from text file
  string dirs [nb_dir];
  ifstream dirnames (dirlist.c_str(), ios::in);
  for (int i=0; i<nb_dir; i++)
    dirnames >> (dirs[i]);
  dirnames.close();

  // for or multi-cpus
  
  // filename
  string path_csv = path + dirs[0];
  string particules_filelist = outputdir + dirs[0] + "/particules_file_list.txt";
  string hits_filelist = outputdir + dirs[0] + "/hits_file_list.txt";
  system (("mkdir " + outputdir + dirs[0]).c_str());
  system (("ls " + path_csv + " | grep particle > " + particules_filelist).c_str());
  system (("ls " + path_csv + " | grep truth > " + hits_filelist).c_str());

  // count the number of lines of text file
  system (("cat " + particules_filelist + " | wc -l > result.txt").c_str());

  // read nb of directories in text file
  ifstream nfiles ("result.txt", ios::in);
  int nb_files = read_value<int> (nfiles);
  cout << "nb files = " << nb_files << endl;
  nfiles.close();

  string particule_file_names [nb_files];
  ifstream particule_files (particules_filelist.c_str(), ios::in);
  for (int i=0; i<nb_files; i++)
    particule_files >> particule_file_names[i];
  particule_files.close();
 
  string hit_file_names [nb_files];
  ifstream hit_files (hits_filelist.c_str(), ios::in);
  for (int i=0; i<nb_files; i++)
    hit_files >> hit_file_names[i];
  hit_files.close();

  for (int i=0; i< nb_files; i++)
    { string particule_filename = path_csv + "/" + particule_file_names[i];
      string hit_filename = path_csv + "/" + hit_file_names[i];
      // send the nb of lines and columns of the file to result.txt
      system (("cat " + particule_filename + " | wc -l > result.particules.txt").c_str());
      system (("cat " + hit_filename + " | wc -l > result.hits.txt").c_str());
      system (("awk '{print NF}' " + particule_filename + " | sort -nu | tail -n 1 >> result.particules.txt").c_str());
      system (("awk '{print NF}' " + hit_filename + " | sort -nu | tail -n 1 >> result.hits.txt").c_str());
      // rewrite file without YES, NO and ,
      system (("sed 's/YES/1/g; s/NO/0/g; s/,/ /g' " + particule_filename + " > " + outputdir + particule_file_names[i]).c_str());
      system (("sed 's/YES/1/g; s/NO/0/g; s/,/ /g' " + hit_filename + " > " + outputdir + hit_file_names[i]).c_str());
    }
  /*      
  ifstream file (filepath.c_str(), ios::in);
  assert (!file.fail());

  // read nb lines & columns
  ifstream elements ("result.txt", ios::in);
  int Nlines = read_value<int> (elements);
  int Ncolumns = read_value<int> (elements);
  cout << "nb lines = "<< Nlines << endl;
  cout << "nb columns = " << Ncolumns << endl;
  elements.close();

  string chain;
  getline (file, chain);
  cout << chain << endl;
  mol::matrix<double> data (Nlines, Ncolumns);
  for (int i=2; i<=Nlines; i++)
    (data[i]).read(file);
  // mol::vector<float> entete (Ncolumns);
  // entete.read(file);
  cout << data[1];
  cout << data[2];
  cout << data;
  file.close();
  */
  //  filenames.close();
}
