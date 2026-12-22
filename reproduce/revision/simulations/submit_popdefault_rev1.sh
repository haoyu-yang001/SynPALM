#!/bin/bash
# POP-GWAS default settings (POP-TOOLS) in the split-relatives design:
#   ./submit_popdefault_rev1.sh [first=1] [last=200] [n_chunks=250] [miss list, colon-separated, default 0.5:0.75]
#SBATCH --job-name=rev1_popdef
#SBATCH --output=<PROJECT_DIR>/logs/sim_rev1/popdef_%a.out
#SBATCH --error=<PROJECT_DIR>/logs/sim_rev1/popdef_%a.err
#SBATCH --partition=xlin_ice,xlin,sapphire,hsph,shared,serial_requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=0-12:00
BASE=<PROJECT_DIR>
if [ -z "$SLURM_ARRAY_TASK_ID" ]; then
  sbatch --array=${1:-1}-${2:-200} --export=ALL,NCH=${3:-250},MISS=${4:-0.5:0.75} "$0"; exit 0
fi
module load R/4.4.1-fasrc01
MK=<INTEL_ONEAPI_DIR>/mkl/2024.2/lib/intel64
export LD_LIBRARY_PATH=$MK:$LD_LIBRARY_PATH LD_PRELOAD=$MK/libmkl_rt.so
export MKL_INTERFACE_LAYER=GNU,LP64 MKL_THREADING_LAYER=SEQUENTIAL MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd $BASE
Rscript simulation_code/rev1/typeIerror_split_popdefault_rev1.R $SLURM_ARRAY_TASK_ID $NCH ${MISS//:/,}
