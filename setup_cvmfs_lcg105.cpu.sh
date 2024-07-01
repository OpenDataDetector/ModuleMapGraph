#!/bin/sh -i
# setup appropriate LCG 105 release via cvmfs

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
# fi

# if test -e /etc/centos-release && grep 'CentOS Linux release 7' /etc/centos-release; then
#   lcg_os=centos7
# else 
# #  if test -e /etc/redhat-release && grep 'Red Hat Enterprise Linux release 9.3' /etc/redhat-release; then
#   if [[ -f /etc/redhat-release ]]; then
#     if grep -q 'Red Hat Enterprise Linux release 9' /etc/redhat-release ]]; then
#       echo -e RHEL found
#       lcg_os=el9
#      fi
#     else
#       if command -v lsb_release &> /dev/null
#       then
#         lcg_os=el9
#       fi
#     if [[ -z sys ]]; then
#       echo "Unsupported system" 1>&2
#       return
#     fi
#   fi
# fi

lcg_release=LCG_105
lcg_compiler=gcc12-opt
lcg_platform=x86_64-${lcg_os}-${lcg_compiler}
lcg_view=/cvmfs/sft.cern.ch/lcg/views/${lcg_release}/${lcg_platform}
echo -e setup location: $lcg_view

source ${lcg_view}/setup.sh
# extra variables required to build acts
export DD4hep_DIR=${lcg_view}

