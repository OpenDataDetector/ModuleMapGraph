#***********************************************************************
#* Module Map Graph library
#* Trace reconstruction in LHC
#* copyright © 2025 COLLARD Christophe
#* Laboratoire des 2 Infinis de Toulouse - France (L2IT)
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

# extract GraphBuilder function pointers in the shared object GraphBuilder.so
GraphBuilder = ctypes.CDLL ('./build/lib/GraphBuilder.double.so', mode=ctypes.RTLD_GLOBAL)

# convenient python wrapper for __cuda_sum
# it does all job with types convertation
# from python ones to C++ ones

# testing, sum of two arrays of ones and output head part of resulting array

# It additionally needs the ctypes type as torch type
def as_tensor (pointer, shape, torch_type):
    arr = (pointer._type_ * prod(shape)).from_address(
        ctypes.addressof(pointer.contents))
    return torch.frombuffer (arr, dtype=torch_type).view(*shape)

def as_vector (pointer, size, torch_type):
    arr = (pointer._type_ * size).from_address(
        ctypes.addressof(pointer.contents))
    return torch.frombuffer (arr, dtype=torch_type).view(size)

def as_gpu_vector (pointer, size, torch_type):
    arr = (pointer._type_ * size).from_address(
        ctypes.addressof(pointer.contents))
    return torch.frombuffer (arr, dtype=torch_type).view(size) #.cuda()

def as_cupy_vector (pointer, size, dtype, owner=None):
    sizeByte = size * cupy.dtype(dtype).itemsize
    mem = cupy.cuda.UnownedMemory (pointer, sizeByte, owner)
    memptr = cupy.cuda.MemoryPointer (mem, 0)
    return cupy.ndarray (size, dtype=cupy.float32, memptr=memptr)


'''
mem = cp.cuda.MemoryPointer(
    cp.cuda.UnownedMemory(
        raw_ptr.value,
        dims[0] * dims[1] * dims[2] * cp.dtype(cp.float32).itemsize,
        None),
    0)
cupy_array = cp.ndarray(dims, dtype=cp.float32, memptr=mem)
cupy_array = cp
    .asarray(cupy_array, dtype=cp.float32)
    .reshape(dims[2], dims[1], dims[0])
image_array = cp.transpose(cupy_array, axes=(1, 2, 0))
'''


#    mem = cupy.cuda.UnownedMemory(addressof(GraphBuilder_R(0)), nb_nodes, owner=None, device_id=1)
#    memptr = cupy.cuda.MemoryPointer(mem, offset=0)
#    arr = cupy.ndarray((nb_nodes,), dtype=cupy.float32, memptr=memptr, strides=(nb_nodes))
#    print(arr)
#    return cupy.array (arr, dtype=cupy.array).view(size)
#    return cupy.ndarray(shape=0,
#               dtype=np.float32,
#               memptr=memptr)
#    return cupy.array([2, 3, 5])

def pDevice2CuPyArray (pDevice, span, dtype, owner=None):
    sizeByte = span * cupy.dtype(dtype).itemsize
    mem = UnownedMemory (pDevice, sizeByte, owner)#(pDevice, sizeByte, owner)
    memptr = MemoryPointer (mem, 0)
    return cupy.ndarray (span, dtype, memptr)



if __name__ == '__main__':
    size=int(1024*1024)
    options = (c_char_p * 25) (
      b'GraphBuilder.exe',
      b'--gpu-nb-blocks=512',
      b'--gpu-core=1',
      b'--gpu-nb-events=1',
      b'--input-dir=/sps/atlas/a/avallier/itk/GNN4ITkTeam/acorn/run_v5/feature_store/ttbar_uncorr/pu200/valset',
      b'--input-filename-pattern=event',
      b'--input-module-map=/sps/atlas/s/scaillou/itk/GNN4ITkTeam/sandbox/MMG/ModuleMapGraph/module_map/ModuleMap_closest_all_dr_rel24_89809evts_double.tol1e-10',
      b'--input-strip-modules=stripModules_v00_2023-06-07.root',#
      b'--strip-hit-pair=False',#
      b'--output-dir=OUTPUT_DIR_GEN',
      b'--give-true-graph=True',
      b'--save-graph-on-disk-graphml=True',
      b'--save-graph-on-disk-npz=True',
      b'--save-graph-on-disk-pyg=False',
      b'--save-graph-on-disk-csv=True',
      b'--min-pt-cut=1',
      b'--min-nhits=3',
      b'--phi-slice=False',#
      b'--cut1-phi-slice=0.',#
      b'--cut2-phi-slice=0.',#
      b'--eta-region=False',#
      b'--cut1-eta=0.',#
      b'--cut2-eta=0.',#
      b'--restart-from=0',
      b'--end-at=10')



    devID = 1

    nb_events = GraphBuilder.GraphBuilder (len(options), options)
    print ("nb events = ", nb_events)
#    x = torch.rand(100)
#    print (type (x))
#    print (x)
#    p = ctypes.cast (x.data_ptr(), ctypes.POINTER(ctypes.c_float))
#    print (type (p))
#    GraphBuilder.build (c_char_p (b'event00000'), p, ...)

    cupy.cuda.Device(devID)
#    GraphBuilder.build_event (event)
    GraphBuilder.build_all_events()
    nb_nodes = GraphBuilder.nb_nodes ()
    nb_edges = GraphBuilder.nb_edges ()
    print ("nb nodes = ", nb_nodes)
    print ("nb edges = ", nb_edges)

    hitID = torch.empty (nb_nodes, dtype=torch.uint64)
    uint64_ptr = ctypes.cast (hitID.data_ptr(), ctypes.POINTER(ctypes.c_uint64))
    GraphBuilder.hitID_cpu (uint64_ptr)
    hitID_py = as_vector (uint64_ptr, nb_nodes, torch.int64)
    print ("hitsID =", hitID_py)

#    v_gpu = torch.empty (nb_nodes, dtype=torch.float, device='cuda:1')
#    float_ptr_gpu = ctypes.cast (v_gpu.data_ptr(), ctypes.POINTER(ctypes.c_float))
#
#    GraphBuilder.R (float_ptr_gpu, event)
#    R_py_gpu = as_vector (float_ptr_gpu, nb_nodes, torch.float)
#    print ("R gpu = ", R_py_gpu)

    v = torch.empty (nb_nodes, dtype=torch.float)
    float_ptr = ctypes.cast (v.data_ptr(), ctypes.POINTER(ctypes.c_float))

    GraphBuilder.R_cpu (float_ptr)
    R_py = as_vector (float_ptr, nb_nodes, torch.float)
    print ("R = ", R_py)

    GraphBuilder.z_cpu (float_ptr)
    z_py = as_vector (float_ptr, nb_nodes, torch.float)
    print ("z = ", z_py)

    GraphBuilder.eta_cpu (float_ptr)
    eta_py = as_vector (float_ptr, nb_nodes, torch.float)
    print ("eta = ", eta_py)

    GraphBuilder.phi_cpu (float_ptr)
    phi_py = as_vector (float_ptr, nb_nodes, torch.float)
    print ("phi = ", phi_py)

    w = torch.empty (nb_edges, dtype=torch.int)
    int_ptr = ctypes.cast (w.data_ptr(), ctypes.POINTER(ctypes.c_int))

    GraphBuilder.edge_source_cpu (int_ptr)
    edge_source_py = as_vector (int_ptr, nb_edges, torch.int)
    print ("edge source = ", edge_source_py)

    GraphBuilder.edge_target_cpu (int_ptr)
    edge_target_py = as_vector (int_ptr, nb_edges, torch.int)
    print ("edge_target = ", edge_target_py)

    v2 = torch.empty (nb_edges, dtype=torch.float)
    float_ptr2 = ctypes.cast (v2.data_ptr(), ctypes.POINTER(ctypes.c_float))

    GraphBuilder.dR_cpu (float_ptr2)
    dR_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("dR = ", dR_py)

    GraphBuilder.dz_cpu (float_ptr2)
    dz_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("dz = ", dz_py)

    GraphBuilder.deta_cpu (float_ptr2)
    deta_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("deta = ", deta_py)

    GraphBuilder.dphi_cpu (float_ptr2)
    dphi_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("deta = ", dphi_py)

    GraphBuilder.phi_slope_cpu (float_ptr2)
    phi_slope_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("phi_slope = ", phi_slope_py)

    GraphBuilder.r_phi_slope_cpu (float_ptr2)
    r_phi_slope_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("r_phi_slope = ", r_phi_slope_py)

#    y = as_tensor(p, shape, torch.float)
#    y = as_tensor (R, shape, torch.float)
#    for event in range(nb_events):
#        GraphBuilderBuildEvent (event)
#    GraphBuilderBuildAllEvents ()
#    with torch.cuda.device(1):
#        shape = (nb_events,1)
#        y = as_tensor (R, shape, torch.float)
    GraphBuilder.save_csv()
    GraphBuilder.Destructor()

shape = (2, 3, 4)
x = torch.zeros(shape)
x[1,0,0] = 10

p = ctypes.cast(x.data_ptr(), ctypes.POINTER(ctypes.c_float))

y = as_tensor (p, shape, torch.float)

print(y)  # Print created tensor

x[1,1,0] = 3.  # Modify original

print(x)
print(y)  # Print again

#cuda0 = torch.device('cuda:0')
#cuda1 = torch.device('cuda:1')

#with torch.cuda.device(1):
#    x.cuda1()





'''
    cupy.cuda.Device(devID)
#    GraphBuilder.build_event (event)
    GraphBuilder.build ()
    nb_nodes = GraphBuilder.nb_nodes (event)
    nb_edges = GraphBuilder.nb_edges (event)
    print ("nb nodes = ", nb_nodes)
    print ("nb edges = ", nb_edges)

    hitID = torch.empty (nb_nodes, dtype=torch.uint64)
    uint64_ptr = ctypes.cast (hitID.data_ptr(), ctypes.POINTER(ctypes.c_uint64))
    GraphBuilder.hitID_cpu (uint64_ptr, event)
    hitID_py = as_vector (uint64_ptr, nb_nodes, torch.int64)
    print ("hitsID =", hitID_py)

#    v_gpu = torch.empty (nb_nodes, dtype=torch.float, device='cuda:1')
#    float_ptr_gpu = ctypes.cast (v_gpu.data_ptr(), ctypes.POINTER(ctypes.c_float))
#
#    GraphBuilder.R (float_ptr_gpu, event)
#    R_py_gpu = as_vector (float_ptr_gpu, nb_nodes, torch.float)
#    print ("R gpu = ", R_py_gpu)

    v = torch.empty (nb_nodes, dtype=torch.float)
    float_ptr = ctypes.cast (v.data_ptr(), ctypes.POINTER(ctypes.c_float))

    GraphBuilder.R_cpu (float_ptr, event)
    R_py = as_vector (float_ptr, nb_nodes, torch.float)
    print ("R = ", R_py)

    GraphBuilder.z_cpu (float_ptr, event)
    z_py = as_vector (float_ptr, nb_nodes, torch.float)
    print ("z = ", z_py)

    GraphBuilder.eta_cpu (float_ptr, event)
    eta_py = as_vector (float_ptr, nb_nodes, torch.float)
    print ("eta = ", eta_py)

    GraphBuilder.phi_cpu (float_ptr, event)
    phi_py = as_vector (float_ptr, nb_nodes, torch.float)
    print ("phi = ", phi_py)

    w = torch.empty (nb_edges, dtype=torch.int)
    int_ptr = ctypes.cast (w.data_ptr(), ctypes.POINTER(ctypes.c_int))

    GraphBuilder.edge_source_cpu (int_ptr, event)
    edge_source_py = as_vector (int_ptr, nb_edges, torch.int)
    print ("edge source = ", edge_source_py)

    GraphBuilder.edge_target_cpu (int_ptr, event)
    edge_target_py = as_vector (int_ptr, nb_edges, torch.int)
    print ("edge_target = ", edge_target_py)

    v2 = torch.empty (nb_edges, dtype=torch.float)
    float_ptr2 = ctypes.cast (v2.data_ptr(), ctypes.POINTER(ctypes.c_float))

    GraphBuilder.dR_cpu (float_ptr2, event)
    dR_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("dR = ", dR_py)

    GraphBuilder.dz_cpu (float_ptr2, event)
    dz_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("dz = ", dz_py)

    GraphBuilder.deta_cpu (float_ptr2, event)
    deta_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("deta = ", deta_py)

    GraphBuilder.dphi_cpu (float_ptr2, event)
    dphi_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("deta = ", dphi_py)

    GraphBuilder.phi_slope_cpu (float_ptr2, event)
    phi_slope_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("phi_slope = ", phi_slope_py)

    GraphBuilder.r_phi_slope_cpu (float_ptr2, event)
    r_phi_slope_py = as_vector (float_ptr2, nb_edges, torch.float)
    print ("r_phi_slope = ", r_phi_slope_py)

#    y = as_tensor(p, shape, torch.float)
#    y = as_tensor (R, shape, torch.float)
#    for event in range(nb_events):
#        GraphBuilderBuildEvent (event)
#    GraphBuilderBuildAllEvents ()
#    with torch.cuda.device(1):
#        shape = (nb_events,1)
#        y = as_tensor (R, shape, torch.float)
    GraphBuilder.save()
    GraphBuilder.Destructor()

shape = (2, 3, 4)
x = torch.zeros(shape)
x[1,0,0] = 10

p = ctypes.cast(x.data_ptr(), ctypes.POINTER(ctypes.c_float))

y = as_tensor (p, shape, torch.float)

print(y)  # Print created tensor

x[1,1,0] = 3.  # Modify original

print(x)
print(y)  # Print again

#cuda0 = torch.device('cuda:0')
#cuda1 = torch.device('cuda:1')

#with torch.cuda.device(1):
#    x.cuda1()
'''