#!/usr/bin/env bash
# A624, data only: genome-wide donor x cell type pseudobulks of public CELLxGENE Census atlases (processed counts), a second independent atlas for
# organs that had one. No expression is read here. Usage: RUN_LOG_NAME=a624_fetch_<lane> paper/common/run.sh <this> <lane>
set -eu
out=${SCCC_DATA:-/mnt/max8tb/data/CoPhaser_data/cancer_circadian}/atlas_wg
build=/home/maxine/Documents/paychere/scCircadianCancer/legacy/desync/common/build_pseudobulk.py
py=$(conda info --base)/envs/census_env/bin/python
get() {  # name dataset [options]
  local name=$1 id=$2; shift 2
  [ -f "$out/$name/pseudobulk.h5ad" ] && { echo "$name: there"; return; }
  mkdir -p "$out/$name"; echo "== $(date '+%F %T') $name $id"
  "$py" -W ignore "$build" "$id" "$out/$name" --threads 6 "$@"
}
adult="disease == 'normal'"
case $1 in
  a) get gtex_eraslan 4ed927e9-c099-49af-b8ce-a2652d069333
     get artery_hu 43245158-5ae1-4e71-a9a6-67eef49c26bc --where "$adult"
     get muscle_ageing b3c9904b-2ffd-4038-8620-ee1c5b072e9c --where "$adult"
     get striatum c893ddc3-f25b-45e2-8c9e-155918b4261c --where "$adult" ;;
  c) get hcl_thyroid 2adb1f8a-a6b1-4909-8ee8-484814e2d4bf --where "$adult and tissue == 'thyroid gland'" ;;
  b) get adipose_sn 9d8e5dca-03a3-457d-b7fb-844c75735c83 --where "$adult"
     get skin_reynolds f0f0d7c4-3bec-428e-9539-c99d36548d96 --where "$adult"
     get oesophagus_epithelium b07fb54c-d7ad-4995-8bb0-8f3d8611cabe --where "$adult"
     get cerebellum_vermis 4976b234-9028-4b4b-8a2f-8ac59d636219 --where "$adult"
     get cerebellum_lateral a59ba9fa-1407-4f15-8c56-d3637421570d --where "$adult" ;;
esac
