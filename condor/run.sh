#!/bin/bash
# One Condor job: extract.py over all RECO files of one sample.
#   run.sh <sample>
# Set in extract.sub (environment): CONTAINER, RECO_BASE, OUT_DIR, REPO, BIND.
# RECO files are found at ${RECO_BASE}/<sample>_run*/plain/RECO/*.root
# (the layout of a file-mode run of the bnl-epic-condor-test framework).
set -euo pipefail
sample=$1
mkdir -p "${OUT_DIR}"
exec apptainer exec ${BIND:+-B "${BIND}"} "${CONTAINER}" \
  python3 "${REPO}/scripts/extract.py" "${RECO_BASE}/${sample}_run*/plain/RECO/*.root" "${OUT_DIR}/${sample}.npz"
