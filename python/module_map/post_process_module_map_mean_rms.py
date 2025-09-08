#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2024 VALLIER Alexis
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

import sys
import os
from python.module_map.clean_module_map import clean_module_map
from python.module_map.compute_module_map_mean_rms import compute_mean_rms
import argparse

def post_process_module_map_mean_rms(file_in,file_out,threshold_factor_rms=0,tolerance=0):
    """
    Take a module map with feature sum and sumSq, clean it (remove single occurence) and compute mean and rms
    If a rms threshold factor is provided, the min/max values in the module map
    are replaced by the capped mean +/- n*rms values
    """
    temp_file=f"{file_out}.temp"
    clean_module_map(file_in,temp_file)
    compute_mean_rms(temp_file,file_out)
    os.remove(temp_file)

if __name__=="__main__":

    parser = argparse.ArgumentParser(description=
    """From one module map with sum and sumSq of features, clean it first (remove single occurence)
    then compute the mean and rms.
    If a rms threshold factor is provided, the min/max values in the module map
    are replaced by the capped mean +/- n*rms values"""
    )

    parser.add_argument('-i',"--inputFile",type=str,required=True)
    parser.add_argument('-o',"--outputFile",type=str,required=True)
    parser.add_argument('-n',"--threshold_factor_rms",type=float,default=0)
    parser.add_argument('-t',"--tolerance",type=float,default=0)
    args=parser.parse_args()

    post_process_module_map_mean_rms(args.inputFile,args.outputFile,args.threshold_factor_rms,args.tolerance)
