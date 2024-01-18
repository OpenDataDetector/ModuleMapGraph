# Standalone C++ code to Compute a Module Map and to build Graph from it

## Compilation

### With MPI

```
source configure.sh
source MPI/scripts/compile.mpi.sh
``````

### Without MPI

* First run environment setup script:  
  `. source.sh`
* Second run the compilation script:  
  `source scripts/compile.sh`

## To convert csv file to root format  

* define file parameters in `root_converter.sh`:
```  
    --input-dir= (containing csv files)  
    --output-dir=
```
* execute the script:  
  `sh scripts/root\ converter.sh`  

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

* First parameter the file `scripts/ModuleMapCreator.sh`  
* Second run the script with the command: `sh scripts/ModuleMapCreator.sh`  

## To build graph / graph true  

* First parametrize the file `scripts/GraphBuilder.sh`
* Second run the script with the command: `scripts/GraphBuilder.sh`
