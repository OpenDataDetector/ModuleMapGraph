#!/bin/sh -i
# setup appropriate LCG 107 release via cvmfs

gcc_version=${1:-'gcc13'}

if [[ $gcc_version == 'gcc13' ]];then
    lcg_compiler="gcc13-opt"
elif [[ $gcc_version == 'gcc11' ]];then
    lcg_compiler="gcc11-opt"
else
    echo "Unsupported gcc_version $gcc_version, please use either 'gcc13' or 'gcc11'"
    exit
fi

if test -e /etc/centos-release && grep 'CentOS Linux release 7' /etc/centos-release; then
  lcg_os=centos7
elif test -e /etc/centos-release && grep 'CentOS Stream release 8' /etc/centos-release; then
  lcg_os=centos8
# not centos. Check for RHEL  
elif test -e /etc/redhat-release && grep 'Linux release 9' /etc/redhat-release; then
  lcg_os=el9
else
  echo "Unsupported system" 1>&2
  return
fi

lcg_release=LCG_107
lcg_platform=x86_64-${lcg_os}-${lcg_compiler}
lcg_view=/cvmfs/sft.cern.ch/lcg/views/${lcg_release}/${lcg_platform}
echo -e setup location: $lcg_view

source ${lcg_view}/setup.sh