#-------------------  
#to compile the code  
#-------------------  
* First run environment setup script:  
  . source.sh
* Second run the compilation script:  
  sh scripts/compile.sh

#----------------------------------  
#to convert csv file to root format  
#----------------------------------  
* define file parameters in root\ converter.sh:  
    --input-dir= (containing csv files)  
    --output-dir=
* execute the script:  
  sh scripts/root\ converter.sh  

#----------------  
# events location  
#----------------  
* Place the event files in the directory "events"  
events should be in one of the following formats  
event000000001-hits.root  
event000000001-hits.csv  
event000000001-truth.csv  
event000000001-particles.root  
event000000001-particle.csv  
Each event should include 2 files, one called hits or truth in root or csv format, and another one called particles in root or csv format

#------------------------  
# to build the Module Map  
#------------------------  
* First parameter the file scripts/GraphBuilder.sh  
* Second run the script with the command: sh scripts/GraphBuilder.sh  

#----------------------------  
# to build graph / graph true  
#----------------------------  
* First parameter the file scripts/GraphBuilder.sh
* Second run the script with the command: scripts/GraphBuilder.sh
