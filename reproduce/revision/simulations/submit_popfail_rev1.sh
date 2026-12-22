#!/bin/bash
# POP-GWAS original form vs Syn-PALM, relatives split between labelled and unlabelled sets.
#   ./submit_popfail_rev1.sh <first> <last> <n_chunks> <synpalm 0/1> <vc ids e.g. 1:2:3> <subdir> <designs e.g. random:split> <miss e.g. 0.5:0.75:0.9> <reps>
# array index -> (design, miss, rep), rep fastest
#SBATCH --job-name=rev1_popfail
#SBATCH --output=<PROJECT_DIR>/logs/sim_rev1/popfail_%A_%a.out
#SBATCH --error=<PROJECT_DIR>/logs/sim_rev1/popfail_%A_%a.err
#SBATCH --partition=xlin_ice,xlin,sapphire,hsph,shared,serial_requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=0-08:00
BASE=<PROJECT_DIR>
if [ -z "$SLURM_ARRAY_TASK_ID" ]; then
  sbatch --array=$1-$2 --export=ALL,NCH=$3,SYN=$4,VCS=$5,SUB=$6,DES=$7,MISS=$8,REPS=$9 "$0"; exit 0
fi
IFS=: read -ra D <<< "$DES"; IFS=: read -ra M <<< "$MISS"
i=$((SLURM_ARRAY_TASK_ID - 1)); rep=$((i % REPS + 1)); j=$((i / REPS)); mi=$((j % ${#M[@]})); di=$((j / ${#M[@]}))
module load R/4.4.1-fasrc01
MK=<INTEL_ONEAPI_DIR>/mkl/2024.2/lib/intel64
export LD_LIBRARY_PATH=$MK:$LD_LIBRARY_PATH LD_PRELOAD=$MK/libmkl_rt.so
export MKL_INTERFACE_LAYER=GNU,LP64 MKL_THREADING_LAYER=SEQUENTIAL MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd $BASE
Rscript simulation_code/rev1/typeIerror_popfail_rev1.R $rep ${D[$di]} ${M[$mi]} $NCH $SYN $VCS $SUB
