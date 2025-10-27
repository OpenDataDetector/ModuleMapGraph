#!/usr/bin/env python
import sys
import argparse

def split_files_in_batch(list_alldumps,nFilesPerBatch):
    """Split the dump files listed in the txt file in batches"""
    
    if(not list_alldumps.endswith('.txt')):
        print(f"Error : file listing the dumps should ends with '.txt' , while {list_alldumps} was provided")
        sys.exit(1)    

    with open(list_alldumps) as f:
        dumps = f.readlines()
    
    batches = [ dumps[i:i+nFilesPerBatch] for i in range(0,len(dumps),nFilesPerBatch) ]
    
    for b,batch in enumerate(batches):
        
        list_batch = list_alldumps.replace('.txt',f"_{b}.txt")
        
        with open(list_batch,'w') as f:
            for dump in batch:
                f.write(dump)
                
                
if __name__=="__main__":
    
    parser = argparse.ArgumentParser(description=
    """From a list of dump files make N sub-list to make some batches"""
    )
    parser.add_argument('-i',"--dumpFileList",type=str,required=True)
    parser.add_argument('-n',"--nFilesPerBatch",type=int,required=True)
    args=parser.parse_args()
    
    split_files_in_batch(args.dumpFileList,args.nFilesPerBatch)