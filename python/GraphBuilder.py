#/***************************************************************
# * Tracking project library - L2IT
# * Trace reconstruction in LHC
# * copyright © 2024 COLLARD Christophe
# * copyright © 2024 Centre National de la Recherche Scientifique
# * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
# ***************************************************************/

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

# comment following lines @NERSC
GraphBuilder = ctypes.CDLL ('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_program_options.so', mode=ctypes.RTLD_GLOBAL)
GraphBuilder = ctypes.CDLL ('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_python39.so', mode=ctypes.RTLD_GLOBAL)
GraphBuilder = ctypes.CDLL ('/pbs/software/centos-8-x86_64/boost/boost_1_84_0/stage/lib/libboost_numpy39.so', mode=ctypes.RTLD_GLOBAL)
GraphBuilder = ctypes.CDLL ('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libCore.so', mode=ctypes.RTLD_GLOBAL)
GraphBuilder = ctypes.CDLL ('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libTree.so', mode=ctypes.RTLD_GLOBAL)
# end of comment @NERSC
GraphBuilder = ctypes.CDLL ('./build/lib/GraphBuilder.so', mode=ctypes.RTLD_GLOBAL)


#----------------------------------
def __GraphBuilderBuildAllEvents():
#----------------------------------
    build_all_events = GraphBuilder.GraphBuilderBuildAllEvents
    build_all_events.argtypes = None
    return build_all_events

#------
# nodes
#------

#----------------------
#def __GraphBuilder_R():
#----------------------
#    R = GraphBuilder.GraphBuilder_R
#    R.argtypes = [c_int]
#    R.restype = c_void_p
#    R.restype = POINTER (ctypes.c_float)
#    return R


# create __GraphBuilder function with get_GraphBuilder()
GraphBuilderBuildAllEvents = __GraphBuilderBuildAllEvents()
#GraphBuilder_R = __GraphBuilder_R()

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

def as_gpu_vector (pDevice : int, span : int, dtype : type, owner=None):
    sizeByte = span * cupy.dtype(dtype).itemsize
    mem = cupy.cuda.UnownedMemory (pDevice, sizeByte, owner)#(pDevice, sizeByte, owner)
    memptr = MemoryPointer (mem, 0)
    return cupy.ndarray(span, dtype=dtype, memptr=memptr)

#    mem = cupy.cuda.UnownedMemory(addressof(GraphBuilder_R(0)), nb_nodes, owner=None, device_id=1)
#    memptr = cupy.cuda.MemoryPointer(mem, offset=0)
#    arr = cupy.ndarray((nb_nodes,), dtype=cupy.float32, memptr=memptr, strides=(nb_nodes))
#    print(arr)
#    return cupy.array (arr, dtype=cupy.array).view(size)
#    return cupy.ndarray(shape=0,
#               dtype=np.float32,
#               memptr=memptr)
    return cupy.array([2, 3, 5])

def pDevice2CuPyArray (pDevice : int, span : int, dtype : type, owner=None):
    sizeByte = span * cupy.dtype(dtype).itemsize
    mem = UnownedMemory (pDevice, sizeByte, owner)#(pDevice, sizeByte, owner)
    memptr = MemoryPointer (mem, 0)
    return cupy.array (span, dtype=dtype, memptr=memptr)

if __name__ == '__main__':
    size=int(1024*1024)
    options = (c_char_p * 22) (
      b'GraphBuilder.exe',
      b'--gpu-nb-blocks=512',
      b'--gpu-nb-events=1',
      b'--input-dir=1event',
      b'--input-filename-pattern=event',
      b'--input-module-map=ModuleMap.90k',
      b'--input-strip-modules=stripModules_v00_2023-06-07.root',
      b'--strip-hit-pair=False',
      b'--output-dir=OUTPUT_DIR_GEN',
      b'--give-true-graph=True',
      b'--save-graph-on-disk-graphml=False',
      b'--save-graph-on-disk-npz=False',
      b'--save-graph-on-disk-pyg=False',
      b'--save-graph-on-disk-csv=False',
      b'--min-pt-cut=1',
      b'--min-nhits=3',
      b'--phi-slice=False',
      b'--cut1-phi-slice=0.',
      b'--cut2-phi-slice=0.',
      b'--eta-region=False',
      b'--cut1-eta=0.',
      b'--cut2-eta=0.')

    nb_events = GraphBuilder.GraphBuilder (len(options), options)
    print ("nb events = ", nb_events)

    event = 0
    devID = 1
    cupy.cuda.Device(devID)
    GraphBuilder.build_event (event)
    nb_nodes = GraphBuilder.nb_nodes (event)
    nb_edges = GraphBuilder.nb_edges (event)
    print ("nb nodes = ", nb_nodes)
    shape = (nb_nodes,1)
    R = GraphBuilder.R (event)

#    Rgpu = cuda.array () #torch.zeros (nb_nodes,device='cuda') #torch.cuda.FloatTensor(2,1)
#    pu = ctypes.cast(Rgpu.data_ptr(), ctypes.POINTER(ctypes.c_float))
#    pu = GraphBuilder_R (0)

    v_gpu = cupy.empty (nb_nodes, dtype=cupy.float32)
#    float_gpu_ptr = ctypes.cast (v_gpu.data_ptr(), ctypes.POINTER(ctypes.c_uint64))
    v_gpu = R
    v_cpu = cupy.asnumpy (v_gpu)
    print ("v cpu = ", v_cpu)

#    puCuPy = pDevice2CuPyArray (addressof(pu), nb_nodes, cupy.float32, devID)
    R_gpu = as_gpu_vector (R, nb_nodes, cupy.float32, devID)
    R_reshaped = cupy.reshape (R_gpu, nb_nodes, 'C')
#    R_gpu_cpu = cupy.asnumpy (R_gpu[0])
    print ("translation to CPU: ", type(R_gpu))
    print ("R_gpu shape = ", R_gpu.shape)
    print ("R_gpu reshaped = ", R_reshaped.shape)
#    punp = x_cpu = puCuPy.cupy.ndarray.get()
    #punp = cupy.asnumpy(puCuPy)
    print ("device = ", cupy.cuda.runtime.getDevice)
#    R_cpu = cupy.asnumpy(R_gpu) #, device='gpu', gpu_id=1)
#    R_gpu.detach().cpu().numpy()

    x_gpu1 = cupy.array([2, 3, 5])
    x_cpu = cupy.asnumpy(x_gpu1)
    print ("x cpu = ", x_cpu)
#    puCuPy.get_device()
#    puTorch = torch.from_dlpack(puCuPy)
#    capsule = torch.utils.dlpack.to_dlpack(puCuPy)
#    py_list = pu.tolist(device='cuda')
#    pt_tensor = torch.as_tensor(cupy_array, device='cuda')
#    z = as_gpu_vector (pu, nb_nodes, torch.float)
#    z.is_cuda
#    print ("on device = ", z.get_device())
#    Rgpu = as_gpu_vector (R, nb_nodes, cupy.cfloat)
#tensor.detach().cpu().numpy()

    hitID = torch.empty (nb_nodes, dtype=torch.uint64)
    uint64_ptr = ctypes.cast (hitID.data_ptr(), ctypes.POINTER(ctypes.c_uint64))
    GraphBuilder.hitID_cpu (uint64_ptr, event)
    hitID_py = as_vector (uint64_ptr, nb_nodes, torch.int64)
    print ("hitsID =", hitID_py)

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
