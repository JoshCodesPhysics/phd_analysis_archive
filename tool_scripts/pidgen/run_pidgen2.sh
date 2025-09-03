#!/bin/bash
echo "Running PIDGen2 for MagUp"
# export X509_USER_PROXY=/afs/cern.ch/user/j/jhorswil/x509up_u145143
export BINARY_TAG=x86_64-centos7-gcc10-opt
source /cvmfs/lhcb.cern.ch/lib/LbEnv -c BINARY_TAG
lb-conda pidgen python /afs/cern.ch/work/j/jhorswil/BDD_analysis/pidgen_ops/pidgen_b2dd.py "$@"
# python /afs/cern.ch/work/j/jhorswil/BDD_analysis/pidgen_ops/pidgen_b2dd.py
echo "Script has finished"

