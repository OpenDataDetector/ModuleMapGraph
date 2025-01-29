mpirun -np 6 $1/build/mpi/MPI/ModuleMapCreator.mpi.exe \
    --input-dir=$2 \
    --output-module-map=$3/ModuleMap.$4.root \
    --min-pt-cut=1. \
    --min-nhits=3 \
    --drsel=$5 \
    --closest-to-vertex=$6 \
    --nan2zero=$7 \
    --log=$3 

