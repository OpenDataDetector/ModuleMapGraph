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

#-----------------------  
#to build the Module Map  
#-----------------------  
* First parameter the file scripts/GraphBuilder.sh  
* Second run the script with the command: sh scripts/GraphBuilder.sh  

#---------------------------  
#to build graph / graph true  
#---------------------------  
* First parameter the file scripts/GraphBuilder.sh
* Second run the script with the command: scripts/GraphBuilder.sh