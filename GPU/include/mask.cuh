/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA mask
#endif

#include <string>
#include <iostream>
//#include <boost/regex.hpp>
#include <colors>
#include <CUDA_prescan>

//=============
class CUDA_mask
//=============
{
  private:
    int _size, _blocks;
    bool *_cuda_mask;
    int *_cuda_mask_sum;

  public:
    CUDA_mask () {_size = 0;}
    CUDA_mask (int, int);
    ~CUDA_mask ();

    void init (int, int);
    int scan (int);
    void reverse (int);

    inline int size () {return _size;}
    inline bool* cuda_mask () {return _cuda_mask;}
    inline int* cuda_mask_sum () {return _cuda_mask_sum;}
};
