#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

mkdir $MMG_path/log
ln -sf $MMG_path/build/g++/bin $MMG_path/build
PS3='please choose a program to profile: '
programs=("Module Map Creator" "Module Map File Merger" "Graph Builder" "Graph Builder (GPU nvprof)" "Graph Builder (GPU ncu)" "Graph Builder (GPU nvc)" "Graph Builder (GPU nsys)" "Edge Layer Connector (ncu)" "Root Converter" "Return to main menu")
select opt in "${programs[@]}"; do
  case $opt in
    "Module Map Creator")
      gprof source $MMG_path/scripts/ModuleMapCreator.sh > ModuleMapCreator.gprof
      echo -e log written in file ModuleMapCreator.gprof
      ;;
    "Module Map File Merger")
      gprof source $MMG_path/MPI/scripts/ModuleMapFileMerger.sh > ModuleMapFileMerger.gprof
      echo -e log written in file ModuleMapFile Merger.gprof
      ;;
    "Graph Builder")
      gprof $MMG_path/build/bin/GraphBuilder.exe > GraphBuilder.gprof
      echo -e log written in file GraphBuilder.gprof
      ;;
    "Graph Builder (GPU nvprof)")
      ln -sf $MMG_path/build/nvcc/bin $MMG_path/build/bin
      /usr/local/cuda-12.1/bin/nvprof ./build/bin/GraphBuilder.cu.exe --gpu-nb-blocks=512 --gpu-core=1 --gpu-nb-events=1 \
                                                                      --input-dir=2024events \
                                                                      --input-filename-pattern=ttbar_uncorr_pu200_v5_event \
                                                                      --input-module-map=/scratch_ssd/chcollar/Tracking/ModuleMap_closest_all_dr_rel24_89809evts_double.tol1e-10 \
                                                                      --input-strip-modules=stripModules_v00_2023-06-07.root \
                                                                      --strip-hit-pair=False \
                                                                      --output-dir=OUTPUT_DIR_GEN \
                                                                      --give-true-graph=True \
                                                                      --save-graph-on-disk-graphml=True \
                                                                      --save-graph-on-disk-npz=True \
                                                                      --save-graph-on-disk-pyg=True \
                                                                      --save-graph-on-disk-csv=True \
                                                                      --restart-from=0 \
                                                                      --end-at=2
      ;;
    "Graph Builder (GPU ncu)")
      [[ -d install/bin ]] && rm install/bin
      ln -sf $MMG_path/install/nvcc/bin $MMG_path/install/bin
      [[ -d install/lib ]] && rm install/lib
      ln -sf $MMG_path/install/nvcc/lib $MMG_path/install/lib
      [[ -d install/lib64 ]] && rm install/lib64
      ln -sf $MMG_path/install/nvcc/lib64 $MMG_path/install/lib64
      [[ -d OUTPUT_DIR_GEN ]] && rm -Rf OUTPUT_DIR_GEN
      /usr/local/cuda-12.4/bin/ncu --set full -o profile-GB --target-processes all ./install/nvcc/bin/GraphBuilder.cu.exe \
                                                 --gpu-nb-blocks=64 --gpu-core=1 --gpu-nb-events=1 \
                                                 --gpu-max-blocks=1024 \
                                                 --input-dir=/scratch_ssd/collard/valset \
                                                 --input-filename-pattern=ttbar_uncorr_pu200_v9 \
                                                 --input-module-map=/scratch_ssd/collard/MM.v9/ModuleMap_rel24_ttbar_v9_89809evts_tol1e-10 \
                                                 --output-dir=/scratch_ssd/collard/OUTPUT_DIR_GEN \
                                                 --give-true-graph=True \
                                                 --save-graph-on-disk-graphml=True \
                                                 --save-graph-on-disk-npz=True \
                                                 --save-graph-on-disk-pyg=True \
                                                 --save-graph-on-disk-csv=True \
                                                 --restart-from=0 \
                                                 --end-at=1
      ;;
    "Graph Builder (GPU nvc)")
      ln -sf $MMG_path/build/nvcc/bin $MMG_path/build/
      /usr/local/cuda-12.1/bin/ncu ./build/bin/GraphBuilder.cu.exe --gpu-nb-blocks=512 --input-dir=1event --gpu-nb-events=1 --input-filename-pattern=event --input-module-map=ModuleMap_closest_all_dr_rel24_89809evts_double.tol1e-10 --input-strip-modules=stripModules_v00_2023-06-07.root --strip-hit-pair=False --output-dir=OUTPUT_DIR_GEN --give-true-graph=True --save-graph-on-disk-graphml=True --save-graph-on-disk-npz=True --save-graph-on-disk-pyg=True --save-graph-on-disk-csv=True --min-pt-cut=1 --min-nhits=3 --phi-slice=False --cut1-phi-slice=0. --cut2-phi-slice=0. --eta-region=False --cut1-eta=0. --cut2-eta=0.
      ;;
    "Graph Builder (GPU nsys)")
      ln -sf $MMG_path/install/nvcc/bin $MMG_path/install/
      /usr/local/cuda-12.4/bin/nsys profile --stats=true -t cuda,nvtx --force-overwrite true-o GB-report.nsys-rep ./install/bin/GraphBuilder.cu.exe \
                                                                 --gpu-nb-blocks=512 --gpu-core=1 --gpu-nb-events=1 \
                                                                 --gpu-max-blocks=1024 \
                                                                 --input-dir=2024events \
                                                                 --input-filename-pattern=ttbar_uncorr_pu200_v5_event \
                                                                 --input-module-map=/scratch_ssd/chcollar/Tracking/ModuleMap_closest_all_dr_rel24_89809evts_double.tol1e-10 \
                                                                 --input-strip-modules=stripModules_v00_2023-06-07.root \
                                                                 --strip-hit-pair=False \
                                                                 --output-dir=OUTPUT_DIR_GEN \
                                                                 --give-true-graph=True \
                                                                 --save-graph-on-disk-graphml=True \
                                                                 --save-graph-on-disk-npz=True \
                                                                 --save-graph-on-disk-pyg=True \
                                                                 --save-graph-on-disk-csv=True \
                                                                 --restart-from=0 \
                                                                 --end-at=2
      ;;
    "Edge Layer Connector (ncu)")
      /usr/local/cuda-12.4/bin/ncu -o profile-ELC --target-processes all ./install/bin/EdgeLayerConnector.cu.exe \
                                                                  --gpu-nb-blocks=1024 \
                                                                  --gpu-core=0 \
                                                                  --edge-layer-connector-min-hits=5 \
                                                                  --max-hits-per-track=30 \
                                                                  --edge-layer-connector-weights-cut=0.01 \
                                                                  --input-dir=/scratch_ssd/collard/1dump_pyg \
                                                                  --input-filename-pattern=csv \
                                                                  --output-dir=/scratch_ssd/collard/OUTPUT_DIR_GEN
      ;;
    "Root Converter")
      gprof $MMG_path/GPU/scripts/root_converter.sh > RootConverter.gprof
      echo -e log written in file RootConverter.gprof
      ;;
    "Return to main menu")
      echo -e "\033[34mMain Menu\033[0m"
      break
      ;;
    *) echo -e "\033[31minvalid option\033[0m $REPLY"
      ;;
  esac
  REPLY=
done
