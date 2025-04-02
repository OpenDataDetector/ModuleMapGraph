#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2024 COLLARD Christophe
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

#exit on error
#set -e
[[ -d $Tracking_path/build/bin ]] && rm $Tracking_path/build/bin
ln -sf $Tracking_path/build/nvcc/bin $Tracking_path/build/bin

# Create log directory, or delete data inside
if [[ -d "$Tracking_path/log" ]]; then
    rm -Rf $Tracking_path/log
fi
mkdir $Tracking_path/log

echo  -e "\033[33;34mPlease wait, Graph Builder tests in progress on the 2024 dataset ...\033[0m"
source $Tracking_path/CI/GPU/scripts/GraphBuilder.CI.sh 2024

#genreate dataset and adjust test (non continuouis data filenames)
#rm $Tracking_path/log/* || true
#echo  -e "\033[33;34mPlease wait, Graph Builder tests in progress on the 2024 dataset ...\033[0m"
#source $Tracking_path/CI/CPU/scripts/GraphBuilder-2024.CI.sh
