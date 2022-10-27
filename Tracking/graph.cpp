#ifndef __time_h
#include <time.h>
#endif

#ifndef __colors_hpp
#include "/sps/l2it/collard/simula+/colors.hpp"
#endif

using namespace std;


int main (int argc, char* argv[])
{
  clock_t start, end;
  clock_t start_main, end_main;

  start_main = start = clock();

  cout << green
       << "############# \n"
       << "Input options: \n"
       << "  #module map = " << m_cfg.inputModuleMap << "\n"
       << " true graph ? " << m_cfg.trueGraph << "\n"
       << " save graph ? " << m_cfg.saveGraph << "\n"
       << reset;

  
    end_main = clock();
    cout << red << "cpu time for GraphCreatorWriterModuleTriplet: " << (long double)(end_main-start_main)/CLOCKS_PER_SEC << reset;
};
