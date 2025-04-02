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

ln -sf $Tracking_path/build/mpi/MPI bin 
mv bin $Tracking_path/build/
PS3='please choose a program to execute: '
programs=("Module Map Creator" "Module Map Scheduler (slurm)" "Module Map Reschedule (slurm)" "Return to main menu")
select opt in "${programs[@]}"; do
  case $opt in
    "Module Map Creator")
      source $Tracking_path/MPI/scripts/ModuleMapCreator.mpi.sh
      ;;
    "Module Map Scheduler (slurm)")
      source $Tracking_path/MPI/scripts/ModuleMapScheduler.sh
      ;;
    "Module Map Reschedule (slurm)")
      source $Tracking_path/MPI/scripts/ModuleMapReschedule.sh
      ;;
    "Return to main menu")
      echo -e "\033[34mMain Menu exit\033[0m"
      break
      ;;
    *) echo -e "\033[31minvalid option\033[0m $REPLY"
      ;;
  esac
  REPLY=
done
