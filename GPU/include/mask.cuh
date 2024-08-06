/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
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
    int _size;
    bool *_cuda_mask;
    int *_cuda_mask_sum;
    int *_cuda_sum_size;

  public:
    CUDA_mask (int size);
    ~CUDA_mask ();

    int scan (int);
    void reverse (int);

    inline int size () {return _size;}
    inline bool* cuda_mask () {return _cuda_mask;}
    inline int* cuda_mask_sum () {return _cuda_mask_sum;}
    inline const int* cuda_mask_sum_size () {return _cuda_sum_size;}
};
