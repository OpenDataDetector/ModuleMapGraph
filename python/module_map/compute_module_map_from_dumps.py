#!/usr/bin/env python
import subprocess as proc
import argparse
import os

def compute_module_map_from_one_dump_file(dump,outdir,outfile,ptmin=1.,
                                          deadModules="",eventVeto="",proxy=""):
    """Compute a module map from on dump file"""
    
    cmd=f"ModuleMapCreatorDouble.exe --input-dump={dump} --output-module-map={outdir}/sub_module_maps/{outfile} --min-pt-cut={ptmin} --min-nhits=3 --closest-to-vertex=true --log={outdir}"
    
    if deadModules:
        cmd =f"{cmd} --input-file-dead-modules={deadModules}"
    
    if eventVeto:
        cmd=f"{cmd} --event-veto={eventVeto}"
    
    if proxy:
        proc.run(cmd.split(),env=dict(X509_USER_PROXY=proxy, **os.environ))
    else:
        proc.run(cmd.split())
    

def compute_module_maps_from_dump_files(dumps,outdir,outfile,ptmin=1.,
                                        deadModules="",eventVeto="",proxy=""):
    """From a list of dump files, launch a module map computation for each dump"""
    
    for i,dump in enumerate(dumps):    
        compute_module_map_from_one_dump_file(dump,outdir,f"{outfile}_{i}",ptmin,deadModules,eventVeto,proxy)
        
    # Merge sub module maps
    if len(dumps) > 1:
        cmd=f"ModuleMapFileMergerDouble.exe --input-dir={outdir}/sub_module_maps --output-module-map={outdir}/{outfile}"
        proc.run(cmd.split())
        

def extract_dump_list(dump_list_file):
    """From txt file listing the dump files, make a python list"""
    
    with open(dump_list_file) as f:
        dumps = f.readlines()
        dumps = [ dump.strip() for dump in dumps ]
        
        return dumps
    

if __name__=="__main__":
    
    parser = argparse.ArgumentParser(description=
    """From a list of dump files compute a module map for each dump"""
    )

    parser.add_argument('-i',"--dumpFileList",type=str,required=True)
    parser.add_argument('-d',"--outputDir",type=str,required=True)
    parser.add_argument('-o',"--outputFile",type=str,required=True)
    parser.add_argument('-c',"--ptmin",type=float,default=1.0)
    parser.add_argument('-p',"--gridProxyLoc",type=str,default="")
    parser.add_argument('-m',"--deadModules",type=str,default="")
    parser.add_argument('-v',"--eventVeto",type=str,default="")
    
    
    args=parser.parse_args()

    os.makedirs(f"{args.outputDir}/sub_module_maps",exist_ok=True)

    dumps = extract_dump_list(args.dumpFileList)
    
    compute_module_maps_from_dump_files(dumps,args.outputDir,args.outputFile,args.ptmin,
                                        args.deadModules, args.eventVeto, args.gridProxyLoc)