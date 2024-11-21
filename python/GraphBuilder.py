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

# extract GraphBuilder function pointers in the shared object GraphBuilder.so
#--------------------
def __GraphBuilder():
#--------------------
# comment following lines @NERSC
#    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/python/3.11.9/lib/libpython3.11.so.1.0', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_program_options.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_python39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/boost_1_84_0/stage/lib/libboost_numpy39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libCore.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libTree.so', mode=ctypes.RTLD_GLOBAL)
# end of comment @NERSC
    dll = ctypes.CDLL('./build/lib/GraphBuilder.so', mode=ctypes.RTLD_GLOBAL)
    constructor = dll.GraphBuilder
    constructor.argtypes = [c_int, POINTER(c_char_p)]
    constructor.restype = ctypes.c_int
    return constructor

#------------------------------
def __GraphBuilderDestructor():
#------------------------------
# comment following lines @NERSC
#    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/python/3.11.9/lib/libpython3.11.so.1.0', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_program_options.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_python39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/boost_1_84_0/stage/lib/libboost_numpy39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libCore.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libTree.so', mode=ctypes.RTLD_GLOBAL)
# end of comment @NERSC
    dll = ctypes.CDLL('./build/lib/GraphBuilder.so', mode=ctypes.RTLD_GLOBAL)
    constructor = dll.GraphBuilderDestructor
    constructor.argtypes = None
    return constructor

#------------------------------
def __GraphBuilderBuildEvent():
#------------------------------
# comment following lines @NERSC
#    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/python/3.11.9/lib/libpython3.11.so.1.0', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_program_options.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_python39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/boost_1_84_0/stage/lib/libboost_numpy39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libCore.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libTree.so', mode=ctypes.RTLD_GLOBAL)
# end of comment @NERSC
    dll = ctypes.CDLL('./build/lib/GraphBuilder.so', mode=ctypes.RTLD_GLOBAL)
    build_event = dll.GraphBuilderBuildEvent
    build_event.argtypes = [ctypes.c_int]
    build_event.restype = ctypes.c_int
    return build_event

#----------------------------------
def __GraphBuilderBuildAllEvents():
#----------------------------------
# comment following lines @NERSC
#    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/python/3.11.9/lib/libpython3.11.so.1.0', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_program_options.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_python39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/boost_1_84_0/stage/lib/libboost_numpy39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libCore.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libTree.so', mode=ctypes.RTLD_GLOBAL)
# end of comment @NERSC
    dll = ctypes.CDLL('./build/lib/GraphBuilder.so', mode=ctypes.RTLD_GLOBAL)
    build_all_events = dll.GraphBuilderBuildAllEvents
    build_all_events.argtypes = None
    return build_all_events

#----------------------
def __GraphBuilder_R():
#----------------------
# comment following lines @NERSC
#    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/python/3.11.9/lib/libpython3.11.so.1.0', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_program_options.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_python39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/boost_1_84_0/stage/lib/libboost_numpy39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libCore.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libTree.so', mode=ctypes.RTLD_GLOBAL)
# end of comment @NERSC
    dll = ctypes.CDLL('./build/lib/GraphBuilder.so', mode=ctypes.RTLD_GLOBAL)
    R = dll.GraphBuilder_R
    R.argtypes = [c_int]
#    R.restype = c_void_p
    R.restype = POINTER (ctypes.c_float)
    return R

#-------------------------
def __GraphBuilder_Rcpu():
#-------------------------
# comment following lines @NERSC
#    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/python/3.11.9/lib/libpython3.11.so.1.0', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_program_options.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/1.84.0/lib/libboost_python39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/boost/boost_1_84_0/stage/lib/libboost_numpy39.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libCore.so', mode=ctypes.RTLD_GLOBAL)
    dll = ctypes.CDLL('/pbs/software/centos-8-x86_64/root/6.28.12/lib/libTree.so', mode=ctypes.RTLD_GLOBAL)
# end of comment @NERSC
    dll = ctypes.CDLL('./build/lib/GraphBuilder.so', mode=ctypes.RTLD_GLOBAL)
    R = dll.GraphBuilder_Rcpu
    R.argtypes = [POINTER(ctypes.c_float), ctypes.c_int]
    R.restype = None
    return R

# create __GraphBuilder function with get_GraphBuilder()
GraphBuilder = __GraphBuilder()
GraphBuilderDestructor = __GraphBuilderDestructor()
GraphBuilderBuildEvent = __GraphBuilderBuildEvent()
GraphBuilderBuildAllEvents = __GraphBuilderBuildAllEvents()
GraphBuilder_R = __GraphBuilder_R()
GraphBuilder_Rcpu = __GraphBuilder_Rcpu()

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
    nb_nodes = GraphBuilderBuildEvent (event)
    print ("nb nodes = ", nb_nodes)
    shape = (nb_nodes,1)
#    R = GraphBuilder_R (0);
    R = torch.zeros(nb_nodes)
    p = ctypes.cast(R.data_ptr(), ctypes.POINTER(ctypes.c_float))
    GraphBuilder_Rcpu (p, event)
    y = as_vector (p, nb_nodes, torch.float)
    print (y)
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

y = as_tensor(p, shape, torch.float)

print(y)  # Print created tensor

x[1,1,0] = 3.  # Modify original

print(x)
print(y)  # Print again

#cuda0 = torch.device('cuda:0')
#cuda1 = torch.device('cuda:1')

#with torch.cuda.device(1):
#    x.cuda1()
