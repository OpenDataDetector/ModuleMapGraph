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
dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_program_options.so', mode=ctypes.RTLD_GLOBAL)
dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_python39.so', mode=ctypes.RTLD_GLOBAL)
dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/boost_1_84_0/stage/lib/libboost_numpy39.so', mode=ctypes.RTLD_GLOBAL)
dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libCore.so', mode=ctypes.RTLD_GLOBAL)
dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libTree.so', mode=ctypes.RTLD_GLOBAL)
# end of comment @NERSC
dll = ctypes.CDLL('./build/lib/GraphBuilder.so', mode=ctypes.RTLD_GLOBAL)


#--------------------
def __GraphBuilder():
#--------------------
    constructor = dll.GraphBuilder
    constructor.argtypes = [c_int, POINTER(c_char_p)]
    constructor.restype = ctypes.c_int
    return constructor

#------------------------------
def __GraphBuilderDestructor():
#------------------------------
    constructor = dll.GraphBuilderDestructor
    constructor.argtypes = None
    return constructor

#------------------------------
def __GraphBuilderBuildEvent():
#------------------------------
    build_event = dll.GraphBuilderBuildEvent
    build_event.argtypes = [ctypes.c_int]
    build_event.restype = ctypes.c_int
    return build_event

#----------------------------------
def __GraphBuilderBuildAllEvents():
#----------------------------------
    build_all_events = dll.GraphBuilderBuildAllEvents
    build_all_events.argtypes = None
    return build_all_events

#----------------------
def __GraphBuilder_R():
#----------------------
    R = dll.GraphBuilder_R
    R.argtypes = [c_int]
#    R.restype = c_void_p
    R.restype = POINTER (ctypes.c_float)
    return R

#------------------------------
def __GraphBuilder_hitID_cpu():
#------------------------------
    hitID = dll.GraphBuilder_hitID_cpu
    hitID.argtypes = [POINTER(ctypes.c_uint64), ctypes.c_int]
    hitID.restype = None
    return hitID

#--------------------------
def __GraphBuilder_R_cpu():
#--------------------------
    R = dll.GraphBuilder_R_cpu
    R.argtypes = [POINTER(ctypes.c_float), ctypes.c_int]
    R.restype = None
    return R

#--------------------------
def __GraphBuilder_z_cpu():
#--------------------------
    z = dll.GraphBuilder_z_cpu
    z.argtypes = [POINTER(ctypes.c_float), ctypes.c_int]
    z.restype = None
    return z

#----------------------------
def __GraphBuilder_eta_cpu():
#----------------------------
    eta = dll.GraphBuilder_eta_cpu
    eta.argtypes = [POINTER(ctypes.c_float), ctypes.c_int]
    eta.restype = None
    return eta

#----------------------------
def __GraphBuilder_phi_cpu():
#----------------------------
    phi = dll.GraphBuilder_phi_cpu
    phi.argtypes = [POINTER(ctypes.c_float), ctypes.c_int]
    phi.restype = None
    return phi

# create __GraphBuilder function with get_GraphBuilder()
GraphBuilder = __GraphBuilder()
GraphBuilderDestructor = __GraphBuilderDestructor()
GraphBuilderBuildEvent = __GraphBuilderBuildEvent()
GraphBuilderBuildAllEvents = __GraphBuilderBuildAllEvents()
GraphBuilder_R = __GraphBuilder_R()
GraphBuilder_hitID_cpu = __GraphBuilder_hitID_cpu()
GraphBuilder_R_cpu = __GraphBuilder_R_cpu()
GraphBuilder_z_cpu = __GraphBuilder_z_cpu()
GraphBuilder_eta_cpu = __GraphBuilder_eta_cpu()
GraphBuilder_phi_cpu = __GraphBuilder_phi_cpu()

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

    nb_events = GraphBuilder (len(options), options)
    print ("nb events = ", nb_events)

    event = 0
    devID = 1
    cupy.cuda.Device(devID)
    nb_nodes = GraphBuilderBuildEvent (event)
    print ("nb nodes = ", nb_nodes)
    shape = (nb_nodes,1)
    R = GraphBuilder_R (0)
#    Rgpu = cuda.array () #torch.zeros (nb_nodes,device='cuda') #torch.cuda.FloatTensor(2,1)
#    pu = ctypes.cast(Rgpu.data_ptr(), ctypes.POINTER(ctypes.c_float))
#    pu = GraphBuilder_R (0)

#    puCuPy = pDevice2CuPyArray (addressof(pu), nb_nodes, cupy.float32, devID)
    R_gpu = as_gpu_vector (addressof(R), nb_nodes, cupy.float32, devID)
    print ("translation to CPU: ", type(R_gpu))
#    punp = x_cpu = puCuPy.cupy.ndarray.get()
    #punp = cupy.asnumpy(puCuPy)
    print ("device = ", cupy.cuda.runtime.getDevice)
#    R_cpu = cupy.asnumpy(R_gpu) #, device='gpu', gpu_id=1)
#    R_gpu.detach().cpu().numpy()

    x_gpu1 = cupy.array([2, 3, 5])
    x_cpu = cupy.asnumpy(x_gpu1)
    print ("x cpu = ", x_cpu)
    print ("end print")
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
    q = ctypes.cast (hitID.data_ptr(), ctypes.POINTER(ctypes.c_uint64))
    GraphBuilder_hitID_cpu (q, event)
    hitID_py = as_vector (q, nb_nodes, torch.int64)
    print (hitID_py)

    v = torch.empty (nb_nodes, dtype=torch.float)
    p = ctypes.cast (v.data_ptr(), ctypes.POINTER(ctypes.c_float))

    GraphBuilder_R_cpu (p, event)
    R_py = as_vector (p, nb_nodes, torch.float)
    print (R_py)

    GraphBuilder_z_cpu (p, event)
    z_py = as_vector (p, nb_nodes, torch.float)
    print (z_py)

    GraphBuilder_eta_cpu (p, event)
    eta_py = as_vector (p, nb_nodes, torch.float)
    print (eta_py)

    GraphBuilder_phi_cpu (p, event)
    phi_py = as_vector (p, nb_nodes, torch.float)
    print (phi_py)

#    y = as_tensor(p, shape, torch.float)
#    y = as_tensor (R, shape, torch.float)
#    for event in range(nb_events):
#        GraphBuilderBuildEvent (event)
#    GraphBuilderBuildAllEvents ()
#    with torch.cuda.device(1):
#        shape = (nb_events,1)
#        y = as_tensor (R, shape, torch.float)

    GraphBuilderDestructor()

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
