#!/bin/bash
# properties = {properties}
#
# Adapted from ../../../2026-10-28-generate-aa-pama/workflow/profiles/isys/
# slurm-jobscript.sh -- module set matches the already-validated longdwell
# PMF run's own submit script (mpi/openmpi-x86_64 + mkl/2025.0 resolves
# `lmp` on PATH as ~/opt/bin/lmp, confirmed live 2026-12-15).

module purge
module load mpi/openmpi-x86_64
module load mkl/2025.0

source /home/j_hoermann/envs/snakemake/bin/activate

cd ${{SLURM_SUBMIT_DIR}}

{exec_job}
