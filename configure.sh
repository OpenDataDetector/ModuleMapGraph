#!/bin/sh -i
source setup_cvmfs_lcg.sh
tracking_path=$(pwd)
echo -e 'installation path:' $tracking_path
export PATH=$PATH:$tracking_path/build/bin

