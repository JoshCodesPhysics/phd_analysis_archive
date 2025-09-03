#!/bin/bash
echo "Executing PIDCalib Reweighting script"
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
cross_check_scales=("LOW" "LOW_MEDIUM" "MEDIUM" "HIGH_MEDIUM" "HIGH")
cross_check_variables=("PT" "ETA")
cross_check_tracks=("P1" "P2" "Z1")
track_reqs=("p1_req" "p2_req" "p3_req" "z1_req" "z2_req" "z3_req")
ref_pars=("{\"p1\" : [\"K\", \"DLLK > 6\"]}" "{\"p2\": [\"K\", \"DLLK > 6\"]}" "{\"p3\": [\"Pi\", \"DLLK < 0\"]}" "{\"z1\": [\"K\", \"DLLK > 6\"]}" "{\"z2\": [\"Pi\", \"DLLK < 0\"]}" "{\"z3\": [\"Pi\", \"DLLK < 0\"]}")

year=${years[$2]}
sample="${samples[$2]}"
polarity="${polarities[$3]}"
file_polarity="${file_polarities[$3]}"
tree="TupleB02DsD_Ds2kkpi_D2kpipi/DecayTree"


output_directory="${year}_mag${polarity}"
# Put here if you want to just use the year and polarity histogram, which is more efficient because the make_eff_hists doesn't require the split data
input_directory="${eos_dir}${output_directory}_pidcalib_output_new"

cb_folder=""
if [ $1 -eq 1 ]; then
  cb_folder="resampled_split_mc_rd_data/"
fi
indiv_track_req=""
ref_par=' { "p1" : ["K", "DLLK > 6"], "p2": ["K", "DLLK > 6"], "p3": ["Pi", "DLLK < 0"], "z1" : ["K", "DLLK > 6"], "z2" : ["Pi", "DLLK < 0"], "z3": ["Pi", "DLLK < 0"] } '
if [ $1 -eq 3 ]; then
  indiv_track_req="${track_reqs[$4]}"
  ref_par="${ref_pars[$4]}"
fi

directory="/eos/lhcb/user/j/jhorswil/B2DD_data/modified_root_files/split_mc_rd_data/${cb_folder}B2DD_${file_polarity}_MC_${year}_OutputFile"

if [ $1 -eq 2 ]; then
  ccs=${cross_check_scales[$4]}
  ccv=${cross_check_variables[$5]}
  cct=${cross_check_tracks[$6]}
  output_directory="${output_directory}_${ccs}_${ccv}_FOR_${cct}"
  directory="${directory}_${ccs}_${ccv}_FOR_${cct}"
fi

if [ $1 -eq 3 ]; then
    output_directory="${output_directory}_${indiv_track_req}"
    directory="${directory}_${indiv_track_req}"
fi
if [ $1 -eq 1 ] || [ $1 -eq 3 ]; then
    cb_number=$4 
    output_directory="${output_directory}_p3_ID_CB$((cb_number + 1))"
    directory="${directory}_p3_ID_CB$((cb_number + 1))"
fi

# input_directory="${eos_dir}${input_directory}_pidcalib_output_new"
output_directory="${eos_dir}${output_directory}_pidcalib_output_new/"
directory="${directory}.root"
output_file="${output_directory}pidcalib_efficiencies.root"

echo "Input: ${directory} |  Histo: ${input_directory} | Output: ${output_directory}"

lb-conda pidcalib pidcalib2.ref_calib --sample $sample --magnet $polarity --ref-file $directory --ref-tree $tree --histo-dir $input_directory --bin-vars '{"P": "P", "ETA": "ETA"}' --ref-pars "${ref_par}" --output-file $output_file --verbose

echo "Script has finished"

# ./condor_ForEach /home/jhorswil/lxplus_mount/BDD_analysis/jhorswil_gitlab/tool_scripts/pidcalib/ref_calib_script.sh `seq 0 5` ::: `seq 0 1`
# ./condor_ForEach /home/jhorswil/lxplus_mount/BDD_analysis/jhorswil_gitlab/tool_scripts/pidcalib/ref_calib_script.sh `seq 0 5` ::: `seq 0 1` ::: `seq 0 4` ::: `seq 0 1` ::: `seq 0 2`
# ./condor_ForEach /home/jhorswil/lxplus_mount/BDD_analysis/jhorswil_gitlab/tool_scripts/pidcalib/ref_calib_script.sh `seq 0 5` ::: `seq 0 1` ::: 0 ::: 0 ::: 0 ::: `seq 0 99`
