Tracking_path=$(pwd)
PS3='please choose a compiler: '
compilers=("gcc" "intel icpc" "mpic++" "nvcc" "Clean" "Quit")
select opt in "${compilers[@]}"; do
  case $opt in
    "gcc")
      source $Tracking_path/scripts/compile.gcc.sh
      break
      ;;
    "intel icpc")
      source $Tracking_path/scripts/compile.intel.sh
      break
      ;;
    "mpic++")
      source $Tracking_path/MPI/scripts/compile.mpi.sh
      break
      ;;
    "nvcc")
      source $Tracking_path/GPU/scripts/compile.nvcc.sh
      break
      ;;
    "Clean")
      source clean.sh
      ;;
    "Quit")
      echo "User requested exit"
      exit
      ;;
    *) echo "invalid option $REPLY";;
  esac
done

