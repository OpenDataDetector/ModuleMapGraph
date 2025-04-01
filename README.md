
# Standalone C++ and CUDA code to Compute a Module Map and to build Graph from it

![plot](./logo MMG.png)

<strong>Module Map Graph library</strong>  
Trace reconstruction in LHC  
copyright © 2022,2023,2024,2025 COLLARD Christophe  
copyright © 2022,2023 ROUGIER Charline  

<strong>contributors:</strong>  
CAILLOU Sylvain  
HUTH Benjamin  
KAKATI Nilotpal  
SHIELDS Edward  
STARK Jan  
VALLIER Alexis  

Laboratoire des 2 Infinis de Toulouse - France (L2IT)  

These Source Code Forms are subject to the terms of the Mozilla Public
License, v. 2.0. If a copy of the MPL was not distributed with this
file, You can obtain one at https://mozilla.org/MPL/2.0/.


[[_TOC_]]

## Compilation

To compile the code, use the generic scripts
```console
./mmg.exe
```
In this first menu choose your plateform
```console
1) CPU  2) GPU  3) RTX8000  4) NERSC    5) None
```
Then you will see this menu, choose option 1)
```console
Welcome to the Tracking program  
1) compile code	        5) run nvcc version    9) CI GPU
2) run g++ version      6) run nvc++ version  10) get c++ standard
3) run intel version    7) profile code	      11) Quit
4) run mpi version      8) CI CPU
please choose what you want to do:
```
Then choose the compiler:  
For Module Map construction: recommended are `g++` (option 1) for small statistics test or `mpic++` (option 3) for runs on larger statistics (to be able to use multithreading)  
For Graph construction: recommended are g++ on CPU and nvcc on GPU
```console
1) g++			4) intel icpc	7) nvc++
2) g++ & gprof	5) mpic++		8) Clean
3) clang++		6) nvcc			9) Return to main menu
please choose a compiler:
```


## Build a Module Map

### With g++ compiler 

If from a new session, first configure the package
```console
source configure.cpu.sh
```

Run the module map computation on `.csv` files saved in MY_DATA_DIR 
```console
mkdir run
cd run
../build/g++/CPU/ModuleMapCreator.exe --input-dir=MY_DATA_DIR --output-module-map=MyNiceModuleMap --min-pt-cut=1. --min-nhits=3
```
This will produce two output files `MyNiceModuleMap.triplets.root` and `MyNiceModuleMap.doublets.root`, corresponding to a module map computed for particles with p<sub>T</sub> > 1GeV, leaving at least 3 hits.


### With MPI compiler and slurm

If from a new session, first configure the package
```console
source configure.cpu.sh
````
We assume the input `.csv` files (hits and truth particles) are stored in different batches in subfolders inside a main directory. For instance:
 ```
 MY_DATA_DIR/feature_store_0/event000000001-hits.csv
 MY_DATA_DIR/feature_store_0/event000000001-particles.csv
 MY_DATA_DIR/feature_store_0/event000000002-hits.csv
 MY_DATA_DIR/feature_store_0/event000000002-particles.csv
[...]
MY_DATA_DIR/feature_store_n/event0000000xx-hits.csv
MY_DATA_DIR/feature_store_n/event0000000xx-particles.csv
```
Make a text file listing all the batch subfolders you want to run on. For instance `batch_list.txt` containing:
```txt
feature_store_0
feature_store_1
[...]
feature_store_n
```

Then launch `n` slurm jobs on each batch
```console
mkdir run
cd run
../MPI/scripts/ModuleMapScheduler.sh MY_DATA_DIR batch_list.txt my_output_dir
```
The output directory `my_output_dir` will by automatically created in the `run` directory, and the output of the jobs saved there.
Once the jobs are complete, you need to merge the `n` small Module Maps into a big one:
```console
cd run
cd my_output_dir
mv feature_store_*/*.root . # to have the small Module Map files in the same directory to merge them
cd ..
../build/mpi/bin/ModuleMapFileMerger.exe --input-dir=my_output_dir --output-module-map=my_big_module_map_name
```

## Build Graphs with a Module Map

### With C++

:construction: _Instructions to be written_

### With CUDA

:construction: _Instructions to be written_


## Run CI tests 

:construction: _Instructions in writing_

To launch all the CI tests, either use the main `Tracking.exe` script:

```console
[user@host]$ ./Tracking.exe
Welcome to the Tracking program
1) CPU
2) GPU
3) RTX8000
please choose a platform: 1
CentOS Linux release 7.9.2009 (Core)
setup location: /cvmfs/sft.cern.ch/lcg/views/LCG_105/x86_64-centos7-gcc12-opt
installation path: /pbs/home/a/avallier/itk/GNN4ITkTeam/ModuleMapGraph
1) compile code	        5) run nvcc version    9) get c++ standard
2) run g++ version      6) run nvc++ version  10) Quit
3) run intel version    7) profile code
4) run mpi version      8) CI CPU
please choose what you want to do: 8
```

Or simply run
```bash
$Tracking_path/CI/CPU/scripts/run.CI.cpu.sh
```

<!---
| :warning:  Below the instructions are most probably not up-to date   |
|----------------------------------------------------------------------|

## Parameters for the executables are located in the following locations

## To convert csv file to root format

* define file parameters in `scripts/root_converter.sh`:
```  
    --input-dir= (containing csv files)  
    --output-dir=
```

## Events location  

* Place the event files in the directory "events"  
events should be in one of the following formats  
```
event000000001-hits.root  
event000000001-hits.csv  
event000000001-truth.csv  
event000000001-particles.root  
event000000001-particle.csv
```  
Each event should include 2 files, one called hits or truth in root or csv format, and another one called particles in root or csv format

## To build the Module Map

* define parametera the file `scripts/ModuleMapCreator.sh`
* to use slurm without mpi configure parameters in files 'MPI/scripts/ModuleMapScheduler.sh' and 'slurm/ModuleMapCreator.scheduler.slurm'
* for parallel computing define parameter in `MPI/scripts/ModuleMapCreator.mpi.sh` (giving the number of cores on which you are running the jobs to mpirun)
* to use slurm define parameters in files 'MPI/scripts/ModuleMapScheduler.sh'and in 'slurm/ModuleMapScheduler.slurm'
* to re-schedule missed events during computation define parameters in 'MPI/scripts/ModuleMapScheduler.sh' and in 'slurm/ModuleMapScheduler.slurm'

-->