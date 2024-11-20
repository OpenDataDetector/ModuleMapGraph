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
    build_event.argtypes = [c_int]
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
    R.restype = POINTER (ctypes.c_float)
    return R

# create __GraphBuilder function with get_GraphBuilder()
GraphBuilder = __GraphBuilder()
GraphBuilderDestructor = __GraphBuilderDestructor()
GraphBuilderBuildEvent = __GraphBuilderBuildEvent()
GraphBuilderBuildAllEvents = __GraphBuilderBuildAllEvents()
GraphBuilder_R = __GraphBuilder_R()

# convenient python wrapper for __cuda_sum
# it does all job with types convertation
# from python ones to C++ ones

# testing, sum of two arrays of ones and output head part of resulting array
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
      b'--save-graph-on-disk-graphml=True',
      b'--save-graph-on-disk-npz=True',
      b'--save-graph-on-disk-pyg=True',
      b'--save-graph-on-disk-csv=True',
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
    GraphBuilderBuildEvent (0)
    R = GraphBuilder_R (0);
#    for event in range(nb_events):
#        GraphBuilderBuildEvent (event)
#    GraphBuilderBuildAllEvents ()
    GraphBuilderDestructor()
