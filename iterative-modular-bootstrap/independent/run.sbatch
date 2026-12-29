#!/bin/bash
#SBATCH --job-name=torus-replay
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=0
#SBATCH --output=torus-replay-%j.out

# Submit from the directory containing independent/, examples/ and results/.
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?}"
unset PYTHONPATH
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1

# Give each job a private build, even when multiple jobs share the source.
mkdir -p "$PWD/work"
work=$(mktemp -d "$PWD/work/torus-${SLURM_JOB_ID:?}.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
for k in examples results tests; do
    ln -s "$PWD/$k" "$work/$k"
done
mkdir "$work/independent"
cp independent/{*.hpp,*.cpp,*.py,Makefile} "$work/independent/"
cp -R independent/tests "$work/independent/"
make -C "$work/independent"
cmd=${1:-example}
if [ "$#" -gt 0 ]; then shift; fi
case "$cmd" in
    test)
        make -C "$work/independent" test ;;
    example)
        python3 -Bu "$work/independent/verify.py" --plan examples/recorded/plan.json \
            --run examples/recorded --receipt "work/demo-${SLURM_JOB_ID}.csv" "$@" ;;
    verify|snapshot)
        python3 -Bu "$work/independent/$cmd.py" "$@" ;;
    *)
        echo "Expected example, test, verify or snapshot" >&2
        exit 2 ;;
esac
