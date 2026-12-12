#!/bin/bash
#SBATCH --job-name=ganak-deadlines
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=06:45:00
#SBATCH --output=ganak-deadlines-%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
module load StdEnv/2023 gcc/14.3 boost/1.88.0
module load flint
ulimit -c 0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SLURM_EXPORT_ENV=ALL
out="$PWD/results/$SLURM_JOB_ID"
mkdir -p "$PWD/results"
mkdir "$out"
srun --ntasks=1 --cpus-per-task=192 --cpu-bind=none python3 bench.py "$out"
