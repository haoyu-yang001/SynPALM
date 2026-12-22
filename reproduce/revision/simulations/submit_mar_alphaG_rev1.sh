#!/bin/bash
# MAR on the synthetic phenotype combined with alpha_G-only variants:
#   ./submit_mar_alphaG_rev1.sh <settings e.g. 1-8> <arrays per setting> [n_rep=20]
# array index -> (setting, array), array fastest
#SBATCH --job-name=rev1_maralpha
#SBATCH --output=<PROJECT_DIR>/logs/sim_rev1/maralpha_%A_%a.out
#SBATCH --error=<PROJECT_DIR>/logs/sim_rev1/maralpha_%A_%a.err
#SBATCH --partition=xlin_ice,xlin,sapphire,hsph,shared,serial_requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=0-10:00
BASE=<PROJECT_DIR>
if [ -z "$SLURM_ARRAY_TASK_ID" ]; then
  IFS=- read s1 s2 <<< "$1"; n=$(( (s2 - s1 + 1) * $2 ))
  sbatch --array=1-$n --export=ALL,S1=$s1,NA=$2,NREP=${3:-20} "$0"; exit 0
fi
i=$((SLURM_ARRAY_TASK_ID - 1)); setting=$((S1 + i / NA)); arr=$((i % NA + 1))
module load R/4.4.1-fasrc01
MK=<INTEL_ONEAPI_DIR>/mkl/2024.2/lib/intel64
export LD_LIBRARY_PATH=$MK:$LD_LIBRARY_PATH LD_PRELOAD=$MK/libmkl_rt.so
export MKL_INTERFACE_LAYER=GNU,LP64 MKL_THREADING_LAYER=SEQUENTIAL MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd $BASE
Rscript simulation_code/rev1/mar_alphaG_rev1.R $setting $arr $NREP
