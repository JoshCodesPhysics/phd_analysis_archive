#!/bin/bash
echo "Executing Alternative Binning PIDCalib Efficiency Histogram script"
source ~/.bashrc
source /cvmfs/lhcb.cern.ch/lib/LbEnv -c x86_64-centos7-gcc62-opt
cd /afs/cern.ch/work/j/jhorswil/BDD_analysis/pidcalib/

eos_dir="/eos/lhcb/user/j/jhorswil/pidcalib_output/"

years=(2011 2012 2015 2016 2017 2018)
samples=("21r1" "21" "Turbo15" "Turbo16" "Turbo17" "Turbo18")
# years=(2016 2017 2018)
# samples=("Turbo16" "Turbo17" "Turbo18")
polarities=("up" "down")
file_polarities=("MagUp" "MagDown")
kaon_pion=("Pi" "K")
pidk_cuts=("DLLK < 0" "DLLK > 6")

year=${years[$1]}
sample="${samples[$1]}"
polarity="${polarities[$2]}"
file_polarity="${file_polarities[$2]}"
particle="${kaon_pion[$3]}"
cut="${pidk_cuts[$3]}"

cross_check_scales=("LOW" "LOW_MEDIUM" "MEDIUM" "HIGH_MEDIUM" "HIGH")
cross_check_variables=("PT" "ETA")
cross_check_tracks=("P1" "P2" "Z1")

output_directory="${year}_mag${polarity}"

if [ $# -gt 3 ]
then
ccs=${cross_check_scales[$4]}
ccv=${cross_check_variables[$5]}
cct=${cross_check_tracks[$6]}
output_directory="${output_directory}_${ccs}_${ccv}_FOR_${cct}"
fi

output_directory="${eos_dir}${output_directory}_pidcalib_output_abs_new/"

# echo "Input: ${directory} | Output: ${output_directory}"

lb-conda pidcalib pidcalib2.make_eff_hists --sample $sample --magnet $polarity --particle $particle --pid-cut "${cut}" --bin-var P --bin-var ETA --binning-file alternative_binning.json --output-dir $output_directory --verbose

echo "Script has finished"
