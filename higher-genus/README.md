# T₁ three-point coefficients

[Derivation](METHOD.md) · [Signed OPE intervals](outputs/compared_signs.csv) · [All 286 triples](outputs/final_relevant.csv) · [First-derivative sum](outputs/feedback/renyi.csv)

These bounds combine torus spectral constraints, four-point crossing on the sphere and a family of genus-two partition functions on cyclic three-sheeted covers. The genus-two test follows [Cho, Collier and Yin](https://arxiv.org/abs/1705.05865). It probes a one-parameter subspace of moduli.

The spectral input is the [round-70 torus enclosure](inputs/ordinary70.json) with 353 nonvacuum local ranks. The later T₁ plot uses stage 91. Read [ranks.csv](inputs/ranks.csv) in file order, counting the vacuum row as zero. Its `slot` column is a historical bookkeeping label used by the verifier. It does not assert agreement with any older fitted band of that number. Row 9 has spin one. The eleven relevant scalar indices are 1–8, 10, 11 and 12. The first six scalar indices thus agree with Table 3.

Of 286 unordered triples of eleven relevant scalars, the charge selection rule forbids 140. Using four external fields, sphere crossing supplies 33 upper bounds on OPE squares. Genus two supplies the other 113. Some upper bounds are weak. [The enlarged calculation](outputs/progress.csv) with eleven external fields forces at least 77 nonzero couplings. Signs in Table 3 use the convention $C_{112},C_{116}>0$. The fit comparison is performed after the bounds have been computed.

The first derivative receives negative terms when the sum of the three dimensions and the total descendant level is below $(9\pi+5)c/(36\pi)$. The allowed negative contributions are the primary terms of 000, 011, 022 and 112 and their permutations. The internal charge forbids 111. The retained terms account for at least 97.70% of the positive sum. This percentage bounds the share of a weighted sum, with no statistical interpretation.

## Read the stored result

From this directory, run `python3 -B report/build.py --source outputs --out /tmp/T1_ope.html` to generate the standalone HTML report from the stored CSV data. No optimizer or numerical dependency is required to format the report.

## Replay the supplied functionals

The included distribution pins the files in [FILES.sha256](FILES.sha256). On a Linux CPU allocation with Python 3.12 and the dependencies in [requirements.txt](requirements.txt), run from this directory with a fresh output path. Set the worker count to the allocated number of physical cores.

```sh
sha256sum -c --quiet FILES.sha256
python3.12 -m venv ../.venv-genus
. ../.venv-genus/bin/activate
python -m pip install -r requirements.txt
export OPE_HOME="$PWD"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir checked
python -Bu src/tests.py
python -Bu src/replay.py --workers 1 --output checked
python -Bu src/heldout.py checked
python -Bu src/report_checks.py checked
python -Bu src/print_values.py checked
python -Bu report/build.py --source checked --out checked/T1_ope.html
```

The full replay through `src/replay.py` uses the torus state, rank order and compressed functionals. The held-out comparison then reads [reference](reference/). To stop after verifying the four-field and initial genus-two stage, pass `--first` to the replay script and omit the later commands. The complete historical replay with 16 physical workers took about 20 minutes. The recorded run used Python 3.12.7. Allow more time with one worker.

Only selected derived CSVs are shipped. The raw optimizer search and large intermediate block data are unnecessary for this replay. This calculation checks its own inequalities using the supplied code. The separate modular MPFR verifier does not independently reproduce the sphere or genus-two block calculations.
