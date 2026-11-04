#!/bin/bash -l
# Author: Stephanie P Hao (sphao@bu.edu)
#$ -P your_scc_project          # EDIT: your SCC project
#$ -N ml_bart
#$ -t 2-154
#$ -tc 20
#$ -l h_rt=24:00:00
#$ -pe omp 8
#$ -l mem_per_core=6G
#$ -j y
#$ -m a

set -euo pipefail
echo "[$(date)] Task ${SGE_TASK_ID} on $(hostname) with ${NSLOTS:-1} cores"

module purge
module load R/4.4.3
export OMP_NUM_THREADS="${NSLOTS:-1}"
export MKL_NUM_THREADS="${NSLOTS:-1}"
export OPENBLAS_NUM_THREADS="${NSLOTS:-1}"

BASEDIR="/path/to/fc_btm_pipeline"            # EDIT: pipeline output root (contains sanitized/)
DATADIR="${BASEDIR}/sanitized"
SCRIPT="/path/to/ImmuneArch/scripts/03_ml_hpc/run_rank_ml.R"   # EDIT
OUTBASE="${BASEDIR}/results"
FILELIST="${BASEDIR}/vaccine_files_with_response.tsv"

IDX="${SGE_TASK_ID}"


# ---- STRICT TAB-PARSED READ (SAFE FOR SPACES) ----
IFS=$'\t' read -r RELFILE RESPONSE < <(
  awk -F'\t' -v i=$((IDX+1)) 'NR==i {print $1 "\t" $2}' "${FILELIST}"
)
RESPONSE="${RESPONSE//$'\r'/}"
printf 'RESPONSE=%q\n' "${RESPONSE}"

if [[ -z "${RELFILE:-}" || -z "${RESPONSE:-}" ]]; then
  echo "ERROR: Missing file/response for task ${IDX}. Check ${FILELIST}" >&2
  exit 2
fi

DATAFILE="${RELFILE}"
if [[ ! -f "${DATAFILE}" ]]; then
  echo "ERROR: Data file not found: ${DATAFILE}" >&2
  exit 2
fi

# ---- Infer residualization status from path ----
if [[ "${DATAFILE}" == *"/FC_resid/"* ]]; then
  RESID_TAG="resid"
elif [[ "${DATAFILE}" == *"/FC_no_resid/"* ]]; then
  RESID_TAG="no_resid"
else
  echo "ERROR: Could not infer resid/no_resid from path: ${DATAFILE}" >&2
  exit 2
fi

TAG="$(basename "${DATAFILE}" .csv)"
STAMP="$(date +%Y%m%d_%H%M%S)"
OUTDIR="${OUTBASE}/${RESID_TAG}/bart/${TAG}_${STAMP}"

mkdir -p "${OUTDIR}"

echo "Data     : ${DATAFILE}"
echo "Response : ${RESPONSE}"
echo "Out      : ${OUTDIR}"


Rscript --vanilla "${SCRIPT}" \
  --file "${DATAFILE}" \
  --model bart \
  --response "${RESPONSE}" \
  --outdir "${OUTDIR}" \
  --n_meta_cols 35 \
  --feature_prefix "BTMgsva__" \
  --folds 10 --repeats 5 --seed 42 \
  --test_frac 0.2 --split_seed 123 \
  --bootstrap_ci 0 \
  --bart_n_chains 4 \
  --bart_n_threads "${NSLOTS:-1}" \
  --bart_n_burn 300 \
  --bart_n_samples 600 \
  --bart_n_thin 1 \
  --fi_method permute --fi_max_features 1000 --fi_n_permute 3

echo "[$(date)] Done ${TAG}"
