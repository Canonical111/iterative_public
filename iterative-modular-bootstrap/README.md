# Iterative modular bootstrap

This Python package bounds the central charge and Virasoro spectrum of a compact two-dimensional CFT. It starts from scalar intervals, counts additional primaries with integer multiplicity, inserts the required levels and refines the resulting intervals. It uses torus partition functions and needs no OPE coefficients.

A surviving interval is a necessary condition under the stated assumptions. It does not establish the existence of a CFT. See [the method](docs/method.md), [checks and limitations](docs/checks.md) and [T₂–T₅ results](docs/results.md).

## License

This distribution of the solver and checker uses the [MIT License](LICENSE). The [original notice](docs/boundary-LICENSE.txt) accompanies the reused boundary data. The `Private :: Do Not Upload` classifier guards against accidental uploads to PyPI.

## Ordinary-torus searches

From version 0.2, `hybrid_repair` tries eligible unmodified vectors before estimating a thermal correction. `reuse_basis` can share a simplex basis across objectives. Both options default to `true`. Sharing requires `warm=true` and `full=true`. The generic default is `full=false`, while the T₂ example requests the full space. Version 0.2.1 requires highspy 1.13.1 or newer to release completed models promptly and records the search environment, starts, retries and correction attempts. The [performance notes](docs/performance.md) give the scope, comparison settings and timing protocol. The arithmetic checks run on the actual proposed vectors.

## Independent replay

The [standalone checker](independent/README.md) verifies modular inequalities and interval updates with a separate C++17 and Python implementation. It requires GMP and MPFR development libraries. It builds from a source checkout or source distribution, independently of the solver wheel. From the repository root in a CPU allocation run

```sh
make -C independent
python3 -B independent/verify.py --run examples/recorded --plan examples/recorded/plan.json
```

The example checks 82 inequalities. The [full replay](independent/results/rounds.csv) covered all 10,876 inequalities in 87 historical rounds across the seven T₂–T₅ plans. The interval and table checks agreed under those plans. See the [derivation and assumptions](independent/METHOD.md).

## Replay or run two rounds with the solver

Use a Linux CPU allocation with Python 3.12. From the repository root run

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -c constraints.txt .
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
imb verify examples/recorded --against examples/t2.json --expect-rounds 2 --export work/replayed
imb run examples/t2.json work/t2 --through 2
imb verify work/t2 --against examples/t2.json --bits 832 --receipt work/check.csv
python -m unittest discover -s tests -v
```

The recorded example checks 82 inequalities and ends with 31 mandatory slots and c in [1.1480358827, 1.1481680395]. Verification calls no optimizer. A fresh search can find different valid functionals. Omit `--through` for the full schedule. Use fresh output paths and keep Python assertions enabled.

On Slurm, activate the environment, then use `sbatch --time=0 scripts/run.sbatch verify examples/recorded --against examples/t2.json --expect-rounds 2` on a partition supporting unlimited time. Select a permitted time on partitions with a fixed limit. The wrapper requests two CPUs and 8 GB. For the larger T₃ calculation allow at least 24 GB for five workers. The CLI defaults to one worker outside Slurm. See [timing and dependencies](docs/checks.md).

## Continue a calculation

If the first two rounds completed, check that prefix and reuse it in a new directory.

```sh
imb verify work/t2 --through 2 --against examples/t2.json
imb run examples/t2.json work/continued --from-run work/t2 --after 2 --through 3
```

Prefix replay checks only the requested rounds and ignores the final snapshot. The second command validates the prefix before reusing it. Work from an interrupted round is discarded. A complete replay checks the final snapshot and every transition. Without `--against` the checker accepts the assumptions recorded by the run itself. Provide an external plan and `--expect-rounds` when auditing a specific result.

## Plans and data

| Here | Paper | Archive | Plans |
|---|---|---|---|
| T₂ | T₂ | C148 | `t2.json` |
| T₃ | T₃ | X | `t3.json`, `t3-five-lines.json`, `t3-lines.json` |
| T₄ | T₄ | T | `t4.json`, `t45-pair.json` |
| T₅ | $\widehat{T}_4$ | T gauged | `t5.json`, `t45-pair.json` |

We replayed 10,876 saved inequalities from all 87 rounds of the seven [plans](examples) at 832 bits. The [result tables](results) contain the original physical intervals and the [replay receipts](results/replay.csv) identify their inputs, outputs and witnesses. The receipts alone cannot prove a bound.

The repository includes every witness for the two-round example, two individual line witnesses and a short exclusion. Full searches generate new records. If you have the separate research archive, [import a complete historical run](docs/checks.md#replay-the-historical-results) to check the original records.

## Output files

* `rounds.csv` records outward-rounded charge bounds, physical and auxiliary slot counts, verification precision, versions and hashes of the inputs, solver, plan, options, witnesses and outputs.
* `spectrum.csv` gives rational endpoints, spin, sector, rank and the role of each tracked long slot. The vacuum row reports c. Possible separately resolved currents are in `final.json`. The paired traces share one even sector.
* `plan.json`, `start.json`, each round’s `config.json`, `proved.json` and `new.json`, and `final.json` suffice for full replay. A contradiction instead ends with a verified `contradiction.json` and no final spectrum. A crash or failed replay is inconclusive.
* The solver's `imb verify` ignores presentation CSVs. Use `verify --export` to regenerate them. Use `python -m iterative_modular_bootstrap` if `imb` is unavailable.

The Python API exports `run`, `verify` and `ReplayError`. Successful calls return a list of dictionaries starting with round zero. Check the last entry’s `status` for `outer` or `contradiction`. In Python, set BLAS thread limits before importing NumPy.

Input centers and comparison data come from [Dalimil Mazáč and Zechuan Zheng](https://arxiv.org/abs/2612.41365) and the [accompanying archive](https://github.com/Canonical111/boundary/tree/6cc8ec72a4f6835dd7f71623983b9c11f4e42453/data). See [provenance and scope](docs/provenance.md).
