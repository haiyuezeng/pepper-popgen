#!/bin/bash -l
#SBATCH --job-name=fitcoal
#SBATCH --cpus-per-task=4
# FitCoal 1.1 single-population inference (mu = 6.96e-9, g = 1 yr, genome length 3,107,250 bp).
# NOTE: conversion of the easySFS output into the FitCoal input table (<POP>-sfs.tsv) was not archived.
# Usage: sbatch 06_demographic_history/sfs_fitcoal/02_fitcoal.sh <POP>     (species level: PU BA FR CH AG AN)
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"

POP=${1:?pop}
OUT=${WORK_DIR}/06_demographic_history/fitcoal/${POP}; mkdir -p "${OUT}"; cd "${OUT}"
# ./tables : FitCoal pre-computed tables shipped with FitCoal1.1
java -cp "${FITCOAL_JAR}" FitCoal.calculate.SinglePopDecoder -table ./tables -input ${POP}-sfs.tsv \
    -output ./${POP}-fitout -mutationRate ${MU} -generationTime ${GEN_TIME} -genomeLength 3107250
