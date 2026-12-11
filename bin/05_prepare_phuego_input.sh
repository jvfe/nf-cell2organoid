#!/usr/bin/env bash
# Steps 0 to 2 of cell2organoid script 05 (05_scphuego_net_filtered_re_activity_custom_layers.slurm),
# taken out of the SLURM driver so that a Nextflow task can call them. The logic is the authors':
# the same awk parsing of the script 04 seed CSV, the same resnikbma support filter and the same
# per-run shadow support folder. Only the paths are arguments instead of array-index arithmetic.
#
# Usage: 05_prepare_phuego_input.sh <seed_csv> <support_dir> <prep_dir>
#
# Writes into <prep_dir>:
#   <exp>__raw.txt                   Protein<TAB>RWRS, every valid seed
#   layer_definition.txt             receptor_layer / tf_layer lines, every seed
#   <exp>__resnikbma_supported.txt   the seeds that have a resnikbma similarity file (phuEGO -i)
#   <exp>__dropped_no_resnikbma.txt  the seeds without one
#   layer_definition_supported.txt   the layer file restricted to supported seeds (phuEGO -ldpath)
#   support_shadow/                  the support folder with resnikbma_sim/ cut to the seeds (phuEGO -sf)
#   skipped.txt                      only when fewer than 5 seeds remain; phuEGO is then not run

set -euo pipefail

CSV_FILE="$1"
SUPPORT_DIR="$(readlink -f "$2")"
EXP_DIR="$3"
EXPERIMENT="$(basename "${CSV_FILE}" .csv)"
mkdir -p "${EXP_DIR}"

[[ -d "${SUPPORT_DIR}/resnikbma_sim" ]] || { echo "Missing: ${SUPPORT_DIR}/resnikbma_sim" >&2; exit 2; }
[[ -s "${CSV_FILE}" ]] || { echo "CSV file missing/empty: ${CSV_FILE}" >&2; exit 2; }

# ------------------------------------------------------------
# Step 0) Parse CSV -> seed .txt and layer definition file
#   $1=Protein  $2=SYMBOL  $3=RWRS  $4=seed_source
# ------------------------------------------------------------
RAW_SEED="${EXP_DIR}/${EXPERIMENT}__raw.txt"
LAYER_FILE="${EXP_DIR}/layer_definition.txt"

awk -F',' '
  NR==1 { next }
  $1=="" || tolower($1)=="na" || tolower($1)=="nan" { next }
  $3 !~ /^-?[0-9]+(\.[0-9]+)?([eE]-?[0-9]+)?$/ { next }
  { print $1 "\t" $3 }
' "${CSV_FILE}" > "${RAW_SEED}"

{
  printf "receptor_layer"
  awk -F',' 'NR>1 && $4=="receptor_activity" && $1!="" { printf "\t%s", $1 }' "${CSV_FILE}"
  printf "\n"
  printf "tf_layer"
  awk -F',' 'NR>1 && $4=="tf_activity"        && $1!="" { printf "\t%s", $1 }' "${CSV_FILE}"
  printf "\n"
} > "${LAYER_FILE}"

N_RAW=$(wc -l < "${RAW_SEED}" | awk '{print $1}')
N_REC=$(awk -F',' 'NR>1 && $4=="receptor_activity"' "${CSV_FILE}" | wc -l | awk '{print $1}')
N_TF=$(awk  -F',' 'NR>1 && $4=="tf_activity"'       "${CSV_FILE}" | wc -l | awk '{print $1}')
N_DEG=$(awk -F',' 'NR>1 && $4=="deg_fill"'          "${CSV_FILE}" | wc -l | awk '{print $1}')

echo "Seeds from CSV  : ${N_RAW} total  (receptor=${N_REC}, tf=${N_TF}, deg_fill=${N_DEG})"

if [[ "${N_RAW}" -lt 5 ]]; then
  echo "Too few valid seeds in CSV (N=${N_RAW}). Skipping." | tee "${EXP_DIR}/skipped.txt"
  exit 0
fi

# ------------------------------------------------------------
# Step 1) Keep only seeds that have resnikbma support
# ------------------------------------------------------------
CLEAN_SEED="${EXP_DIR}/${EXPERIMENT}__resnikbma_supported.txt"
DROPPED_SEED="${EXP_DIR}/${EXPERIMENT}__dropped_no_resnikbma.txt"
: > "${CLEAN_SEED}"
: > "${DROPPED_SEED}"

while IFS=$'\t' read -r prot score; do
  [[ -z "${prot}" ]] && continue
  if [[ -f "${SUPPORT_DIR}/resnikbma_sim/${prot}_all.txt" || \
        -f "${SUPPORT_DIR}/resnikbma_sim/${prot}.txt" ]]; then
    printf "%s\t%s\n" "${prot}" "${score}" >> "${CLEAN_SEED}"
  else
    printf "%s\t%s\n" "${prot}" "${score}" >> "${DROPPED_SEED}"
  fi
done < "${RAW_SEED}"

N_SUP=$(wc -l < "${CLEAN_SEED}"  | awk '{print $1}')
N_DRP=$(wc -l < "${DROPPED_SEED}" | awk '{print $1}')

echo "resnikbma-supported : ${N_SUP}"
echo "dropped (no support): ${N_DRP}"

if [[ "${N_SUP}" -lt 5 ]]; then
  echo "Too few resnikbma-supported seeds (N=${N_SUP}). Skipping." | tee "${EXP_DIR}/skipped.txt"
  exit 0
fi

# the layer file keeps only supported proteins, so -ldpath lists nothing missing from the seed file
LAYER_FILE_FILTERED="${EXP_DIR}/layer_definition_supported.txt"
SUPPORTED_PROTS=$(awk '{print $1}' "${CLEAN_SEED}" | sort)

{
  printf "receptor_layer"
  awk -F',' 'NR>1 && $4=="receptor_activity" && $1!=""{ print $1 }' "${CSV_FILE}" \
    | sort | comm -12 - <(echo "${SUPPORTED_PROTS}") \
    | while read -r p; do printf "\t%s" "${p}"; done
  printf "\n"
  printf "tf_layer"
  awk -F',' 'NR>1 && $4=="tf_activity" && $1!=""{ print $1 }' "${CSV_FILE}" \
    | sort | comm -12 - <(echo "${SUPPORTED_PROTS}") \
    | while read -r p; do printf "\t%s" "${p}"; done
  printf "\n"
} > "${LAYER_FILE_FILTERED}"

# ------------------------------------------------------------
# Step 2) Per-run shadow support folder: everything but resnikbma_sim is linked whole,
# resnikbma_sim holds links to the supported seeds only
# ------------------------------------------------------------
SUPPORT_SHADOW="${EXP_DIR}/support_shadow"
mkdir -p "${SUPPORT_SHADOW}/resnikbma_sim"

for item in "${SUPPORT_DIR}"/*; do
  base="$(basename "${item}")"
  [[ "${base}" == "resnikbma_sim" ]] && continue
  ln -sfn "${item}" "${SUPPORT_SHADOW}/${base}"
done

while IFS=$'\t' read -r prot score; do
  [[ -z "${prot}" ]] && continue
  if [[ -f "${SUPPORT_DIR}/resnikbma_sim/${prot}_all.txt" ]]; then
    ln -sfn "${SUPPORT_DIR}/resnikbma_sim/${prot}_all.txt" \
            "${SUPPORT_SHADOW}/resnikbma_sim/${prot}_all.txt"
  elif [[ -f "${SUPPORT_DIR}/resnikbma_sim/${prot}.txt" ]]; then
    ln -sfn "${SUPPORT_DIR}/resnikbma_sim/${prot}.txt" \
            "${SUPPORT_SHADOW}/resnikbma_sim/${prot}_all.txt"
  fi
done < "${CLEAN_SEED}"

# counted with a glob: the phuEGO container has no find
shopt -s nullglob
shadow_links=("${SUPPORT_SHADOW}"/resnikbma_sim/*)
shopt -u nullglob
echo "Shadow sim symlinks : ${#shadow_links[@]}"
