#!/bin/bash

source ~/.bashrc
setup_mf

cd /afs/cern.ch/work/j/jhorswil/BDD_analysis/jhorswil_gitlab/tool_scripts/gbr_reweighting

python /afs/cern.ch/work/j/jhorswil/BDD_analysis/jhorswil_gitlab/tool_scripts/gbr_reweighting/gbr_script.py --random-branch $1