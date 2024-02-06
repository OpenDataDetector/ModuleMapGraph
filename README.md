# Standalone C++ code to Compute a Module Map and to build Graph from it

## To run, compile and profile the codei run Tracking.exe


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

