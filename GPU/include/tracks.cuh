/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA tracks
#endif

//#include <CUDA_mask>
//#include <CUDA_stream_compaction>
#include <CUDA_edges>

//=================================
class CUDA_tracks
//=================================
{
  private:
    int _max_hits_per_track;
    int _max_tracks;
    int *_nb_hits;
    int *_hits;

  public:
    CUDA_tracks (int, int);
    ~CUDA_tracks ();

    template <class T> void add (CUDA_edges<T>&, int);
    template <class T> void reverse_add (CUDA_edges<T>&, int);
    void save (int, std::string&);
};
