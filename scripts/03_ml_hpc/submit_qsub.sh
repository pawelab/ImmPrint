#!/usr/bin/env bash
# Author: Stephanie P Hao (sphao@bu.edu)
set -euo pipefail

# Run from the directory where your qsub_*.qs files live,
# or edit QSDIR below.
QSDIR="$(pwd)"

echo "[$(date)] Submitting task 1-1 for each model from: ${QSDIR}"

qsub "${QSDIR}/qsub_glmnet.qs"
qsub "${QSDIR}/qsub_rf.qs"
qsub "${QSDIR}/qsub_svmradial.qs"
qsub "${QSDIR}/qsub_bart.qs"

echo "[$(date)] Submitted. Check status with: qstat -u ${USER}"

