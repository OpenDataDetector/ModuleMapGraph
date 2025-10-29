#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2024,2025 COLLARD Christophe
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

import numpy as np
import ctypes
from ctypes import *
from numba import cuda
import numpy as np
import torch
from math import prod
import cupy
from cupy.cuda.memory import MemoryPointer, UnownedMemory

# extract EdgeLayerConnector function pointers in the shared object EdgeLayerConnector.so
EdgeLayerConnector = ctypes.CDLL ('install/lib64/libModuleMapGraphCuPyEdgeLayerConnector.so', mode=ctypes.RTLD_GLOBAL)

# convenient python wrapper for __cuda_sum
# it does all job with types convertation
# from python ones to C++ ones

# testing, sum of two arrays of ones and output head part of resulting array

# It additionally needs the ctypes type as torch type
def as_tensor (pointer, shape, torch_type):
    arr = (pointer._type_ * prod(shape)).from_address (ctypes.addressof(pointer.contents))
    return torch.frombuffer (arr, dtype=torch_type).view(*shape)

def as_vector (pointer, size, torch_type):
    arr = (pointer._type_ * size).from_address (ctypes.addressof(pointer.contents))
    return torch.frombuffer (arr, dtype=torch_type).view(size)

def as_gpu_vector (pointer, size, torch_type):
    arr = (pointer._type_ * size).from_address (ctypes.addressof(pointer.contents))
    return torch.frombuffer (arr, dtype=torch_type).view(size) #.cuda()

def as_cupy_vector (pointer, size, dtype, owner=None):
    sizeByte = size * cupy.dtype(dtype).itemsize
    mem = cupy.cuda.UnownedMemory (pointer, sizeByte, owner)
    memptr = cupy.cuda.MemoryPointer (mem, 0)
    return cupy.ndarray (size, dtype=cupy.float32, memptr=memptr)

def pDevice2CuPyArray (pDevice, span, dtype, owner=None):
    sizeByte = span * cupy.dtype(dtype).itemsize
    mem = UnownedMemory (pDevice, sizeByte, owner)#(pDevice, sizeByte, owner)
    memptr = MemoryPointer (mem, 0)
    return cupy.ndarray (span, dtype, memptr)

def pDevice2CuPyArray (pDevice, span, dtype, owner=None):
    sizeByte = span * cupy.dtype(dtype).itemsize
    mem = UnownedMemory (pDevice, sizeByte, owner)#(pDevice, sizeByte, owner)
    memptr = MemoryPointer (mem, 0)
    return cupy.ndarray (span, dtype, memptr)

if __name__ == '__main__':
#    size=int(1024*1024)
    options = (c_char_p * 8) (
      b'EdgeLayerConnector.cu.exe',
      b'--gpu-nb-blocks=512',
      b'--gpu-core=0',
      b'--edge-layer-connector-min-hits=4',
      b'--edge-layer-connector-weights-cut=0.01',
      b'--input-dir=/scratch_ssd/l2it/atlas/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24/v9/ttbar_uncorr/pu200/dead_modules/whole_itk/nominal/feature_store/valset',
      b'--input-filename-pattern=csv',
      b'--output-dir=/scratch_ssd/collard/OUTPUT_DIR_GEN')

    files_options = (c_char_p * 3) (
#      b'/scratch_sas/l2it/atlas/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24_BUGGED/ttbar_uncorr/pu200/MM_uncleaned_minmax/gnn/LATENT128_LN/dump_pyg/',
      b'/scratch_ssd/collard/dump_pyg/',
      b'000001150-hit.csv',
      b'000001150-edge.csv')
    EdgeLayerConnector.EdgeLayerConnector (len(options), options)
    EdgeLayerConnector.read_graph (files_options)
    EdgeLayerConnector.build_tracks ()
    EdgeLayerConnector.filter()
    nb_tracks = EdgeLayerConnector.nb_tracks()
    print ("nb tracks = ", nb_tracks)

    v = torch.empty (nb_tracks, dtype=torch.int)
    nb_hits_ptr = ctypes.cast (v.data_ptr(), ctypes.POINTER(ctypes.c_int))
    EdgeLayerConnector.nb_hits_per_track (nb_hits_ptr)
    nb_hits_py = as_vector (nb_hits_ptr, nb_tracks, torch.int)
    print ("first nb hits = ", nb_hits_py)

    max_hits_per_track = EdgeLayerConnector.max_hits_per_track()
    w = torch.empty (nb_tracks*max_hits_per_track, dtype=torch.int)
    tracks_ptr = ctypes.cast (w.data_ptr(), ctypes.POINTER(ctypes.c_int))
    EdgeLayerConnector.tracks (tracks_ptr)
    tracks_py = as_vector (tracks_ptr, nb_tracks*max_hits_per_track, torch.int)
    print ("hits = ", tracks_py)
    EdgeLayerConnector.save ()
    EdgeLayerConnector.Destructor()
