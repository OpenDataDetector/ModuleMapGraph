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
from clean_module_map import clean_module_map
from compute_module_map_mean_rms import compute_mean_rms

def post_process_module_map_mean_rms(file_in,file_out):
    """Take a module map with feature sum and sumSq, clean it (remove single occurence) and compute mean and rms"""
    temp_file=f"{file_out}.temp"
    clean_module_map(file_in,temp_file)
    compute_mean_rms(temp_file,file_out)
    os.remove(temp_file)

if __name__=="__main__":
    file_in = sys.argv[1]
    file_out = sys.argv[2]
    post_process_module_map_mean_rms(file_in,file_out)
