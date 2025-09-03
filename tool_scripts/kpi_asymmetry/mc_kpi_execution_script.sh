#!/bin/bash
echo "Executing KPiAsymmetryTool script"
source ~/.bashrc
source /cvmfs/lhcb.cern.ch/lib/LbEnv -c x86_64-centos7-gcc62-opt
cd /afs/cern.ch/work/j/jhorswil/BDD_analysis/AsymmetryTools/projects/KPiTwoTrackAsymmetry/

eos_dir="/eos/lhcb/user/j/jhorswil/kpi_asymmetry_output/"

years=(2011 2012 2015 2016 2017 2018)
polarities=("magup" "magdown")
file_polarities=("MagUp" "MagDown")
cross_check_scales=("LOW" "LOW_MEDIUM" "MEDIUM" "HIGH_MEDIUM" "HIGH")
cross_check_variables=("PT" "ETA")
cross_check_tracks=("P1" "P2" "Z1")

year=${years[$2]}
polarity="${polarities[$3]}"
file_polarity="${file_polarities[$3]}"

directory="/eos/lhcb/user/j/jhorswil/B2DD_data/modified_root_files/split_mc_rd_data/split_mc_rd_data/B2DD_${file_polarity}_MC_${year}_OutputFile"
output_dir="${year}_${polarity}"
if [ $1 -eq 1 ]
then
ccs=${cross_check_scales[$4]}
ccv=${cross_check_variables[$5]}
cct=${cross_check_tracks[$6]}
directory="${directory}_${ccs}_${ccv}_FOR_${cct}"
output_dir="${output_dir}_${ccs}_${ccv}_FOR_${cct}"
fi
gbr_weighting="gbr_weight"
if [ $1 -eq 2 ]; then
  branch_num=$6
  gbr_weighting="gbr_weight$((branch_num + 1))"
fi

directory="${directory}.root"
output_dir="${eos_dir}${output_dir}_mc_cluster_output/"

echo "Input: ${directory} | Output: ${output_dir}"
rm -r $output_dir

lb-run DaVinci/v44r10p3 python main.py --year $year --polarity $polarity --output_directory $output_dir -f $directory --input_tuple_name TupleB02DsD_Ds2kkpi_D2kpipi/DecayTree --k_px_alias z1_PX --k_py_alias z1_PY --k_pz_alias z1_PZ --pi_px_alias z2_PX --pi_py_alias z2_PY --pi_pz_alias z2_PZ  --k_pidk=8 --pi_pidk=0 --verbose --sweight_var "${gbr_weighting}" --skip_reweighting true

rm ${output_dir}temp_kpipi.root
rm ${output_dir}temp_kspi.root

echo "Script has finished"
