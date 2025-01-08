/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "hits.cuh"

//=====GPU functions for CUDA hits===========================================

__global__ void printfloat (float* vector, int size, char* txt="")
{
  printf ("print vector from hits.cu \n");
  for (int i=0; i<size; i++)
    printf ("\033[31m%f ", vector[i]);
  printf ("\n");
}

__global__ void printint (int* vector, int size, char* txt="")
{
  printf ("print vector from hits.cu \n");
  for (int i=0; i<size; i++)
    printf ("\033[31m%d ", vector[i]);
  printf ("\n");
}

__global__ void printint (int* vector, int start, int stop, char* txt="")
{
  printf ("print vector from hits.cu \n");
  for (int i=start; i<stop; i++)
    printf ("\033[31m%d ", vector[i]);
  printf ("\n");
}

//--------------------------------------------------------
template <class T>
__global__ void init_vector (T* vector, T value, int size)
//--------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    vector[i] = value;
}

//--------------------------------------------------------------------------------------------------------------------------
__global__ void is_module_map_hit (bool *mask, int *hit_indices, uint64_t *MM_ID, int MMsize, uint64_t *hit_ID, int nb_hits)
//--------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= nb_hits || j >= MMsize || mask[i]) return;

  if (MM_ID[j] == hit_ID[i]) {
    mask[i] = true;
    hit_indices[i] = j;
  }
}

//------------------------------------------------------------------------------
__global__ void kill_duplicate_hitID (bool *mask, uint64_t *hit_ID, int nb_hits)
//------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = i + 1 + blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= nb_hits || j >= nb_hits || !mask[i] || !mask[j] || hit_ID[i] != hit_ID[j]) return;

  mask[j] = false;
}

//----------------------------------------------------------------------------
__global__ void module_nb_hits (int *module_nb_hits, int *module, int nb_hits)
//----------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_hits) return;

  if (module[i] != module[i+1] || i == nb_hits-1)
    module_nb_hits[module[i]+1] = i+1;
}

//-----------------------------------------------------------------------------
__global__ void fill_empty_module_indices (int *module_nb_hits, int nb_modules)
//-----------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_modules) return;

  int value = 0;
  if (!module_nb_hits[i+1]) {
    for (int n=i; n>0 && !value; n--) // look for previous not 0 element (for loop due to parallel fill)
      value = module_nb_hits[n]; // starts at i=1 (keep value 0 at i=0)
    module_nb_hits[i+1] = value;
  }
}

//---------------------------------------------------------------------------------------
__global__ void kill_module_without_hit (bool *mask, int *module_nb_hits, int nb_modules)
//---------------------------------------------------------------------------------------
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
   if (i >= nb_modules) return;

   if (!i || module_nb_hits[i]) mask[i] = true; // module containing hits
}

//-------------------------------------------------------------------------------------------------
template <class T>
__global__ void hits_constants (T* cuda_R, T* cuda_eta, T* cuda_phi, T* x, T* y, T* z, int nb_hits)
//-------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_hits) return;

  data_type2 xi = x[i];
  data_type2 yi = y[i];
  data_type2 zi = z[i];
//  data_type2 R = std::sqrt (pow (xi, 2) + pow (yi, 2));
  data_type2 R2 = pow (xi, 2) + pow (yi, 2);
  cuda_R[i] = std::sqrt (R2);
//  data_type2 r3_inv = std::sqrt (1 + pow (zi / (xi+yi), 2));

//  data_type2 r3 = std::sqrt (pow(R, 2) + pow(zi,2));
  data_type2 r3 = std::sqrt (R2 + zi*zi);
  data_type2 theta = (data_type2) 0.5 * acos (zi / r3);
  data_type2 eta = -log (tan (theta));
  cuda_eta[i] = eta;

  cuda_phi[i] = atan2 (yi, xi);
}


//=====Private methods for hits==============================================

//=====Public methods for hits===============================================


//------------------------
template <class T>
CUDA_hits<T>::CUDA_hits ()
//------------------------
{
  _size = _position = 0;
}

//-------------------------
template <class T>
CUDA_hits<T>::~CUDA_hits ()
//-------------------------
{
  _size = _position = 0;

  cudaFree (_cuda_hit_indice);
  cudaFree (_cuda_vertices);
  cudaFree (_cuda_phi);
  cudaFree (_cuda_eta);
  cudaFree (_cuda_R);
  cudaFree (_cuda_z);
  cudaFree (_cuda_y);
  cudaFree (_cuda_x);
//  cudaFree (_cuda_module_id);
  cudaFree (_cuda_hit_id);
}

//-------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
CUDA_hits<T>::CUDA_hits (const CUDA_module_map_doublet<T>& module_map, uint64_t* hitID, uint64_t* moduleID, T* x, T* y, T* z, int size, int blocks)
//-------------------------------------------------------------------------------------------------------------------------------------------------
{
  clock_t start, end;
  clock_t start_MMhits, end_MMhits;
  clock_t start_qs, end_qs;
  clock_t start_scan, end_scan;
  start = clock();
  _position = 0;

  //-------------------------------- get direct access from gpu in wrapped code
  uint64_t *cuda_hit_id, *cuda_module_id;
  T *cuda_x, *cuda_y, *cuda_z;
  int *cuda_vertices;

  std::cout << yellow << "# of hits = " << size << reset;
  cudaMalloc (&cuda_hit_id, size * sizeof(uint64_t));
  cudaMalloc (&cuda_module_id, size * sizeof(uint64_t));
  cudaMalloc (&cuda_x, size * sizeof(T));
  cudaMalloc (&cuda_y, size * sizeof(T));
  cudaMalloc (&cuda_z, size * sizeof(T));
  cudaMemcpy (cuda_hit_id, hitID, size * sizeof(uint64_t), cudaMemcpyHostToDevice);
  cudaMemcpy (cuda_module_id, moduleID, size * sizeof(uint64_t), cudaMemcpyHostToDevice);
  cudaMemcpy (cuda_x, x, size * sizeof(T), cudaMemcpyHostToDevice);
  cudaMemcpy (cuda_y, y, size * sizeof(T), cudaMemcpyHostToDevice);
  cudaMemcpy (cuda_z, z, size * sizeof(T), cudaMemcpyHostToDevice);
GPU_ERROR_CHECK (cudaGetLastError());
// ------------------end

  //----------------------
  // assign hits to module
  //----------------------

  int nb_modules = module_map.module_map().size();

  bool* cuda_hits_in_MM;
  cudaMalloc (&cuda_hits_in_MM, size * sizeof(bool));
  cudaMemset (cuda_hits_in_MM, 0, size * sizeof(bool));
  int blocks_2d = sqrt (2 * blocks);
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  int grid_hits = ((size + blocks_2d - 1) / blocks_2d);
  int grid_MM = ((nb_modules + blocks_2d - 1) / blocks_2d);
  dim3 grid_dim2d (grid_hits, grid_MM);

  start_MMhits = clock();
  int *cuda_MM_position;
  cudaMalloc (&cuda_MM_position, size * sizeof(int));
  is_module_map_hit <<<grid_dim2d,block_dim_2d>>> (cuda_hits_in_MM, cuda_MM_position, module_map.cuda_modules_ID(), nb_modules, cuda_module_id, size);
  cudaDeviceSynchronize();
  end_MMhits = clock();

  //-----------------------
  // find duplicate hit IDs
  //-----------------------

  dim3 grid_dim_2d (grid_hits, 0.5*(grid_hits+1));
  kill_duplicate_hitID<<<grid_dim_2d,block_dim_2d>>> (cuda_hits_in_MM, cuda_hit_id, size);

  //------------------------------------------------------------------------------------
  // get nb of hits in MM (some hits may not be part of the MM or can be duplicate hits)
  //------------------------------------------------------------------------------------

  start_scan = clock();
  int *cuda_hits_in_MM_sum;
  cudaMalloc (&cuda_hits_in_MM_sum, (size+1) * sizeof(int));
  scan (cuda_hits_in_MM_sum, cuda_hits_in_MM, blocks, size);
  cudaMemcpy (&_size, &(cuda_hits_in_MM_sum[size]), sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
  end_scan = clock();
  std::cout << "nb hits in MM = " << _size << std::endl;

  //-------------------------------------------------------
  // delete hits that are not on a module or duplicate hits
  //-------------------------------------------------------

  uint64_t *cuda_reduced_hit_id, *cuda_reduced_module_id;
  //thrust::device_vector<uint64_t> cuda_reduced_module_id (_size);
  int *cuda_reduced_MM_position;
  T *cuda_reduced_x, *cuda_reduced_y, *cuda_reduced_z;
  cudaMalloc (&cuda_reduced_module_id, _size * sizeof(uint64_t));
  cudaMalloc (&cuda_reduced_hit_id, _size * sizeof(uint64_t));
  cudaMalloc (&cuda_reduced_x, _size * sizeof(T));
  cudaMalloc (&cuda_reduced_y, _size * sizeof(T));
  cudaMalloc (&cuda_reduced_z, _size * sizeof(T));
  cudaMalloc (&cuda_reduced_MM_position, _size * sizeof(T));

  dim3 grid_dim ((size + blocks - 1) / blocks);
  compact_stream<<<grid_dim,blocks>>> (cuda_reduced_hit_id, cuda_hit_id, cuda_hits_in_MM, cuda_hits_in_MM_sum, size);
  compact_stream<<<grid_dim,blocks>>> (cuda_reduced_module_id, cuda_module_id, cuda_hits_in_MM, cuda_hits_in_MM_sum, size);
///  compact_stream<<<grid_dim,blocks>>> (thrust::raw_pointer_cast(cuda_reduced_module_id.data()), cuda_module_id, cuda_hits_in_MM, cuda_hits_in_MM_sum, size);
  compact_stream<<<grid_dim,blocks>>> (cuda_reduced_x, cuda_x, cuda_hits_in_MM, cuda_hits_in_MM_sum, size);
  compact_stream<<<grid_dim,blocks>>> (cuda_reduced_y, cuda_y, cuda_hits_in_MM, cuda_hits_in_MM_sum, size);
  compact_stream<<<grid_dim,blocks>>> (cuda_reduced_z, cuda_z, cuda_hits_in_MM, cuda_hits_in_MM_sum, size);
  compact_stream<<<grid_dim,blocks>>> (cuda_reduced_MM_position, cuda_MM_position, cuda_hits_in_MM, cuda_hits_in_MM_sum, size);

  cudaFree (cuda_reduced_module_id);
  cudaFree (cuda_hits_in_MM_sum);
  cudaFree (cuda_MM_position);
  cudaFree (cuda_hits_in_MM);
  cudaFree (cuda_z);
  cudaFree (cuda_y);
  cudaFree (cuda_x);
  cudaFree (cuda_module_id);
  cudaFree (cuda_hit_id);

  //--------------------
  // sort hits by module
  //--------------------

  start_qs = clock();
  grid_dim = (_size + blocks - 1) / blocks;
  int *cuda_sorted_hit_module;
  cudaMalloc (&cuda_sorted_hit_module, _size * sizeof(int));
  thrust::device_vector<moduleID_map<int>> sorted_vector (_size);
  init_vector<<<grid_dim, blocks>>> (thrust::raw_pointer_cast(&sorted_vector[0]), cuda_reduced_MM_position, _size);
  thrust::sort (thrust::device, sorted_vector.begin(), sorted_vector.end());
  extract_positions<<<grid_dim,blocks>>> (cuda_sorted_hit_module, thrust::raw_pointer_cast(&sorted_vector[0]), _size);
  cudaDeviceSynchronize();

  end_qs = clock();

//  _vertices = std::vector<int> (_size, false);
  _gpu_mem_allocated = true;
  cudaMalloc (&_cuda_hit_id, _size * sizeof(uint64_t));
  cudaMalloc (&_cuda_x, _size * sizeof(T));
  cudaMalloc (&_cuda_y, _size * sizeof(T));
  cudaMalloc (&_cuda_z, _size * sizeof(T));
  cudaMalloc (&_cuda_R, _size * sizeof(T));
  cudaMalloc (&_cuda_eta, _size * sizeof(T));
  cudaMalloc (&_cuda_phi, _size * sizeof(T));
  cudaMalloc (&_cuda_vertices, _size * sizeof(int));
  init_vector<<<grid_dim,blocks>>> (_cuda_vertices, 0, _size);
//  cudaMemcpy (_cuda_vertices, _vertices.data(), _size * sizeof (int), cudaMemcpyHostToDevice);

  grid_dim = (_size + blocks - 1) / blocks;
  sort<<<grid_dim,blocks>>> (_cuda_hit_id, cuda_reduced_hit_id, cuda_sorted_hit_module, _size);
  sort<<<grid_dim,blocks>>> (_cuda_x, cuda_reduced_x, cuda_sorted_hit_module, _size);
  sort<<<grid_dim,blocks>>> (_cuda_y, cuda_reduced_y, cuda_sorted_hit_module, _size);
  sort<<<grid_dim,blocks>>> (_cuda_z, cuda_reduced_z, cuda_sorted_hit_module, _size);
//  hits_constants<<<grid_dim,blocks>>> (_cuda_R, _cuda_eta, _cuda_phi, _cuda_x, _cuda_y, _cuda_z, _size);
  cudaFree (cuda_reduced_z);
  cudaFree (cuda_reduced_y);
  cudaFree (cuda_reduced_x);
  cudaFree (cuda_reduced_hit_id);

  //-----------------------------------------------------------------
  // build vector with nb of hits by module (no matter the module ID)
  //-----------------------------------------------------------------

GPU_ERROR_CHECK (cudaGetLastError());

  int *cuda_sorted_MM_position;
  cudaMalloc (&cuda_sorted_MM_position, _size * sizeof(int));
  sort<<<grid_dim,blocks>>> (cuda_sorted_MM_position, cuda_reduced_MM_position, cuda_sorted_hit_module, _size);
//  int *cuda_hit_indice;
  cudaMalloc (&_cuda_hit_indice, (nb_modules+1) * sizeof(int));
  cudaMemset (_cuda_hit_indice, 0, (nb_modules+1) * sizeof(int));
  module_nb_hits<<<grid_dim,blocks>>> (_cuda_hit_indice, cuda_sorted_MM_position, _size);
  cudaFree (cuda_sorted_MM_position);
  cudaFree (cuda_sorted_hit_module);
  cudaFree (cuda_reduced_MM_position);
  grid_dim = (nb_modules + blocks - 1) / blocks;
  fill_empty_module_indices<<<grid_dim,blocks>>> (_cuda_hit_indice, nb_modules);
  std::cout << green << "nb modules in MM = " << nb_modules << reset;

//  bool *is_empty_module;
//  cudaMalloc (&is_empty_module, nb_modules);
//  empty_modules<<<>>> (is_module_empty, _cuda_hit_indice, nb_modules)
//  cudaFree (is_empty_module);

// ext. part -> reduce modules => faster
//  grid_dim = (nb_modules+1 + blocks - 1) / blocks;
//  cudaMalloc (&_cuda_hit_indice, (nb_modules+1) * sizeof (int));
//  scan (_cuda_hit_indice, cuda_hit_indice, blocks, nb_modules+1);

/*
  int *cuda_sorted_MM_position;
  cudaMalloc (&cuda_sorted_MM_position, _size * sizeof(int));
  sort<<<grid_dim,blocks>>> (cuda_sorted_MM_position, cuda_reduced_MM_position, cuda_sorted_hit_module, _size);
  int *cuda_hit_indice;
  cudaMalloc (&cuda_hit_indice, (nb_modules+1) * sizeof(int));
  cudaMemset (cuda_hit_indice, 0, (nb_modules+1) * sizeof(int));
  module_nb_hits<<<grid_dim,blocks>>> (cuda_hit_indice, cuda_sorted_MM_position, _size);
  cudaFree (cuda_sorted_MM_position);
  cudaFree (cuda_sorted_hit_module);

  grid_dim = (nb_modules+1 + blocks - 1) / blocks;
  bool *mask;
  int *mask_sum;
  int mask_size;
  cudaMalloc (&mask, (nb_modules+1) * sizeof(bool));
  cudaMalloc (&mask_sum, (nb_modules+2) * sizeof(int));
    GPU_ERROR_CHECK (cudaGetLastError());
  cudaMemset (mask, 0, (nb_modules+1) * sizeof(bool));
    GPU_ERROR_CHECK (cudaGetLastError());
  kill_module_without_hit<<<grid_dim,blocks>>> (mask, cuda_hit_indice, nb_modules+1);
  GPU_ERROR_CHECK (cudaGetLastError());
  scan (mask_sum, mask, blocks, nb_modules+1);
  cudaMemcpy (&mask_size, &(mask_sum[nb_modules+1]), sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
  std::cout << "nb module containing hits = " << mask_size << std::endl;
  cudaMalloc (&_cuda_hit_indice, mask_size * sizeof(int));
  grid_dim = (mask_size + blocks - 1) / blocks;
  compact_stream<<<grid_dim,blocks>>> (_cuda_hit_indice, cuda_hit_indice, mask, mask_sum, nb_modules+1);

  cudaFree (mask_sum);
  cudaFree (mask);
GPU_ERROR_CHECK (cudaGetLastError());
*/

  end = clock ();
  std::cout << magenta << "cpu time for " << size << " hits in event: " << (long double)(end - start) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for " << size << " hits in module: " << (long double)(end_MMhits - start_MMhits) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for scan: " << (long double)(end_scan - start_scan) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for quick sort: " << (long double)(end_qs - start_qs) / CLOCKS_PER_SEC << reset;
  std::cout << "initial nb elts = " << size << std::endl;
  std::cout << "nb of elts in MM = " << _size << std::endl;
}

/*

//--------------------------------------------------------------------------------------------
template <class T>
CUDA_hits<T>::CUDA_hits (TTree_hits<T>& TThits, const std::multimap<uint64_t,int>& module_map)
//--------------------------------------------------------------------------------------------
{
  _size = TThits.size();
  _position = 0;
  _hit_indice.push_back (0);
  _gpu_mem_allocated = false;

  std::vector<int> nb_hits (module_map.size(), 0);
  for (std::pair<uint64_t, int> map : TThits.hits_map()) {
    std::_Rb_tree_const_iterator<std::pair<const uint64_t, int>> it = module_map.find (map.first);
    if (it != module_map.end()) {
      int hit_location = map.second;
      if (std::find (_hit_id.begin(), _hit_id.end(), TThits.hit_id(hit_location)) == _hit_id.end()) {
        nb_hits[it->second] += 1;
        _hit_id.push_back (TThits.hit_id (hit_location));
        _x.push_back (TThits.x (hit_location));
        _y.push_back (TThits.y (hit_location));
        _z.push_back (TThits.z (hit_location));
      }
    }
  }

  for (int i=0; i<nb_hits.size(); i++)
    _hit_indice.push_back (_hit_indice[i] + nb_hits[i]);
}


//-------------------------
template <class T>
CUDA_hits<T>::~CUDA_hits ()
//-------------------------
{
  cuda_free ();
}


//------------------------------------------------------------------------------------------------------------------------------
template <class T>
void CUDA_TTree_hits<T>::add_event (std::string& event_id, TTree_hits<T>& TThits, const std::multimap<uint64_t,int>& module_map)
//------------------------------------------------------------------------------------------------------------------------------
{
  assert (! _size);

  _size = TThits.size();
  _hit_indice.push_back (0);
  _event_ID = event_id;

  std::vector<int> nb_hits (module_map.size(), 0);
  for (std::pair<uint64_t, int> map : TThits.hits_map()) {
    std::_Rb_tree_const_iterator<std::pair<const uint64_t, int>> it = module_map.find (map.first);
    if (it != module_map.end()) {
      int hit_location = map.second;
      if (std::find (_hit_id.begin(), _hit_id.end(), TThits.hit_id(hit_location)) == _hit_id.end()) {
        nb_hits[it->second] += 1;
        _hit_id.push_back (TThits.hit_id (hit_location));
        _x.push_back (TThits.x (hit_location));
        _y.push_back (TThits.y (hit_location));
        _z.push_back (TThits.z (hit_location));
      }
    }
  }

  for (int i=0; i<nb_hits.size(); i++)
    _hit_indice.push_back (_hit_indice[i] + nb_hits[i]);

  std::cout << magenta << "nb hits = " << _hit_indice [_hit_indice.size()-1] << reset;
  std::cout << "nb modules = " << nb_hits.size() << std::endl;
}


//--------------------------------------
template <class T>
void CUDA_TTree_hits<T>::DeviceToHost ()
//--------------------------------------
{
  assert (_gpu_mem_allocated);
  _R = _eta = _phi = std::vector<T> (_size);
  cudaMemcpy (_R.data(), _cuda_R, _size * sizeof(T), cudaMemcpyDeviceToHost);
  cudaMemcpy (_eta.data(), _cuda_eta, _size * sizeof(T), cudaMemcpyDeviceToHost);
  cudaMemcpy (_phi.data(), _cuda_phi, _size * sizeof(T), cudaMemcpyDeviceToHost);
}


//--------------------------------------
template <class T>
void CUDA_TTree_hits<T>::HostToDevice ()
//--------------------------------------
{
  if (!_gpu_mem_allocated) {
    assert (_size>0);
    _vertices = std::vector<int> (_size, false);
    _gpu_mem_allocated = true;
    cudaMalloc (&_cuda_hit_id, _size * sizeof(uint64_t));
    cudaMalloc (&_cuda_x, _size * sizeof(T));
    cudaMalloc (&_cuda_y, _size * sizeof(T));
    cudaMalloc (&_cuda_z, _size * sizeof(T));
    cudaMalloc (&_cuda_R, _size * sizeof(T));
    cudaMalloc (&_cuda_eta, _size * sizeof(T));
    cudaMalloc (&_cuda_phi, _size * sizeof(T));
    cudaMalloc (&_cuda_vertices, _size * sizeof(int));
    cudaMalloc (&_cuda_hit_indice, _hit_indice.size() * sizeof(int));

    cudaMemcpy (_cuda_hit_id, _hit_id.data(), _size * sizeof(uint64_t), cudaMemcpyHostToDevice);
    cudaMemcpy (_cuda_x, _x.data(), _size * sizeof(T), cudaMemcpyHostToDevice);
    cudaMemcpy (_cuda_y, _y.data(), _size * sizeof(T), cudaMemcpyHostToDevice);
    cudaMemcpy (_cuda_z, _z.data(), _size * sizeof(T), cudaMemcpyHostToDevice);
    cudaMemcpy (_cuda_hit_indice, _hit_indice.data(), _hit_indice.size() * sizeof (int), cudaMemcpyHostToDevice);
    cudaMemcpy (_cuda_vertices, _vertices.data(), _size * sizeof (int), cudaMemcpyHostToDevice);
  }
}


//-----------------------------------
template <class T>
void CUDA_TTree_hits<T>::cuda_free ()
//-----------------------------------
{
  if (_gpu_mem_allocated) {
    cudaFree (_cuda_hit_indice);
    cudaFree (_cuda_vertices);
    cudaFree (_cuda_phi);
    cudaFree (_cuda_eta);
    cudaFree (_cuda_R);
    cudaFree (_cuda_z);
    cudaFree (_cuda_y);
    cudaFree (_cuda_x);
//    cudaFree (_cuda_hit_id);
    _gpu_mem_allocated = false;
  }
}
*/
