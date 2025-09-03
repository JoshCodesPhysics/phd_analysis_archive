#!/bin/bash

source ~/.bashrc
setup_mf

cd /afs/cern.ch/work/j/jhorswil/BDD_analysis/jhorswil_gitlab/tool_scripts/aodhan_reweighting_scripts

re="^[0-9]+$"
polarity="magup"
lc_polarity="magup"
years=(2011 2012 2015 2016 2017 2018)
year=""
small_kpipi=""
small_kpipi_file=""
# Using integer inputs
if [[ $3 =~ $re ]] ; then
  if [ "$3" == "0" ]; then
    polarity="MagUp"
    lc_polarity="magup"
  else
    polarity="MagDown"
    lc_polarity="magdown"
  fi
  year=${years[$2]}
else
  # Using standard inputs
  if [ "$3" == "$polarity" ]; then
    polarity="MagUp"
    lc_polarity="magup"
  else
    polarity="MagDown"
    lc_polarity="magdown"
  fi
  year=$2
fi


# Different mass range required for earlier years
# Small statistics option available for later years
range=""
if [ $year -gt 2015 ]; then
  small_kpipi="--small-kpipi"
  small_kpipi_file="small/"
else
  range="--range 1810 1925"
fi

eos_dir="/eos/lhcb/user/j/jhorswil/kpi_asymmetry_output"
output_dir="${year}_${lc_polarity}"

ktrack="z1"
ptrack="z2"
if [ $1 -eq 1 ]; then
  ktrack=$7
  ptrack=$8
fi

cb_branch=""
cut="B0_DTF_M_Bc > 0"
if [ $1 -eq 2 ]; then
  cb_number=$7
  cb_branch="p3_ID_CB$((cb_number + 1))"
  output_dir="${output_dir}_${cb_branch}"
  cut="${cb_branch} > 0"
fi
gbr_weighting="gbr_weight"
if [ $1 -eq 3 ]; then
  branch_num=$7
  gbr_weighting="gbr_weight$((branch_num + 1))"
  output_dir="${output_dir}_${gbr_weighting}"
  echo "Using weight ${gbr_weighting}..."
else
gbr_weighting="gbr_weight"
fi

if [ $1 -eq 4 ]; then
  ccs=${cross_check_scales[$7]}
  ccv=${cross_check_variables[$8]}
  cct=${cross_check_tracks[$9]}
  directory="${directory}_${ccs}_${ccv}_FOR_${cct}"
  output_dir="${output_dir}_${ccs}_${ccv}_FOR_${cct}"
fi


data="${eos_dir}/${output_dir}_${ktrack}_${ptrack}_mc_gbr_cluster_output"
echo "Output dir: ${data}"
echo "Input cut: ${cut}"

input_file="/eos/lhcb/user/j/jhorswil/B2DD_data/modified_root_files/split_mc_rd_data/B2DD_${polarity}_MC_${year}_OutputFile.root"
echo "Input file: $input_file"
# run from conda env with all imports

if [ -f $data/${small_kpipi_file}$4/$5/$6/kspi/output_kspi.txt ]; then
  echo "Output asymmetry files already exist. Exiting..."
  # Just in case
  rm $data/${small_kpipi_file}$4/$5/$6/*.root
  rm $data/${small_kpipi_file}$4/$5/$6/*.pdf
  rm $data/${small_kpipi_file}$4/$5/$6/*/*.pdf
  rm $data/${small_kpipi_file}$4/$5/$6/*/*.tex
  rm $data/${small_kpipi_file}$4/$5/$6/*/*.jpg
  rm $data/${small_kpipi_file}$4/$5/$6/*/*.root
  exit 1
fi

if [ -f $data/${small_kpipi_file}$4/$5/$6/temp_kspi.root ]; then
  echo "Reweight files already exist. Skipping reweighting..."
else
  python /afs/cern.ch/work/j/jhorswil/BDD_analysis/jhorswil_gitlab/tool_scripts/aodhan_reweighting_scripts/reweight_control_modes.py \
  --year $year --polarity $lc_polarity --n-estimators $4 --learning-rate $5 --max-depth $6 $small_kpipi \
  --input $input_file \
  --output-directory $data/${small_kpipi_file}$4/$5/$6/ \
  --input-cut "${cut}" \
  --kaon-track "${ktrack}" \
  --pion-track "${ptrack}" \
  --gbr-weighting "${gbr_weighting}"
fi

python /afs/cern.ch/work/j/jhorswil/BDD_analysis/jhorswil_gitlab/tool_scripts/aodhan_reweighting_scripts/plot_reweighted_control_modes.py \
--input $data/${small_kpipi_file}$4/$5/$6/data.root \
--kpipi-input $data/${small_kpipi_file}$4/$5/$6/temp_kpipi.root \
--kspi-input $data/${small_kpipi_file}$4/$5/$6/temp_kspi.root \
--output-directory $data/${small_kpipi_file}$4/$5/$6/ --overwrite

for mode in {kpipi,kspi}; do
  python /afs/cern.ch/work/j/jhorswil/BDD_analysis/jhorswil_gitlab/tool_scripts/aodhan_reweighting_scripts/fit_control_modes.py \
  --input $data/${small_kpipi_file}$4/$5/$6/temp_${mode}.root \
  --control-mode ${mode} \
  $range \
  --output-directory $data/${small_kpipi_file}$4/$5/$6/${mode}/
done

if [ $1 -eq 2 ] || [ $1 -eq 3 ] || [ $1 -eq 4 ]; then
  echo "Removing root and pdf files..."
  rm $data/${small_kpipi_file}$4/$5/$6/*.root
  rm $data/${small_kpipi_file}$4/$5/$6/*.pdf
  rm $data/${small_kpipi_file}$4/$5/$6/*/*.pdf
  rm $data/${small_kpipi_file}$4/$5/$6/*/*.tex
  rm $data/${small_kpipi_file}$4/$5/$6/*/*.jpg
  rm $data/${small_kpipi_file}$4/$5/$6/*/*.root
fi