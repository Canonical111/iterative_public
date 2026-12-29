#!/usr/bin/env bash
#SBATCH --job-name=f1draw
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4850M
#SBATCH --time=0
#SBATCH --output=slurm-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
exec > >(tee run.log) 2>&1
echo "T1 spin-twist plot, one serial kernel, job $SLURM_JOB_ID, host $HOSTNAME"
test "$SLURM_CPUS_PER_TASK" = 1
test "$SLURM_CPUS_ON_NODE" -ge 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_THREAD_LIMIT=1
export TMPDIR="$PWD/tmp-$SLURM_JOB_ID"
mkdir "$TMPDIR"
sha256sum spectrum.csv spin.csv defect.csv defect_spin.csv summary.json >inputs.sha256
sha256sum T1_spin_twist.wl run_plot.wls plot.sbatch >sources.sha256
wolframscript -file "$PWD/run_plot.wls" "$PWD/T1_spin_twist.wl"
sha256sum -c inputs.sha256
sha256sum -c sources.sha256
sha256sum T1_spin_twist.pdf T1_spin_twist.png >images.sha256
