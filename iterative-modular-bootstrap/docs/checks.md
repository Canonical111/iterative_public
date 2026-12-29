# Verification and reproducibility

## Two implementations

The Python package includes `imb verify`, which shares code with the search. A [separate verifier](../independent/README.md) starts from the external plan and raw records. It uses C++ with directed MPFR endpoints for every continuum bound and rewrites the logical implications in Python with exact rational arithmetic. The [derivation](../independent/METHOD.md) describes the fixed-point rows, thermal inequalities, short states, curvature test and infinite tail.

Both implementations verified all seven chains listed below at 832 bits. The [separate receipts](../independent/results/rounds.csv) and [coverage](../independent/results/coverage.csv) contain the independent results. For the original archive use the following command in a compute allocation after building the standalone worker.

```sh
make -C independent
python3 -B independent/snapshot.py T2_T5.zip work/independent --workers 4
```

This check also reconstructs the thresholds, separation flags and counts for 610 physical table rows. Neither verifier establishes the existence of the hypothesized CFT. The remaining sections describe the built-in verifier.

## What to trust

Run `imb verify` on the saved records with the intended physical plan. The verifier rebuilds the vacuum and low scalar intervals, checks their hashes and each stored inequality, recomputes the exact rational implications and compares the resulting states. A successful replay attests to those conditional bounds. It says nothing about optimality or whether the assumptions define a CFT.

* `--against` checks the hypotheses, the orders and promotion policy, and the options explicitly set in the comparison plan. For a configuration saved before version 0.2, missing `hybrid_repair` and `reuse_basis` mean `false` in both verifiers. An explicit `true` for either setting cannot match that prefix. This applies to `--from-run` too. A longer comparison plan can cover a recorded prefix. `--expect-rounds` checks the number of verified rounds.
* `--through N` audits only the first N complete transitions, even after an interruption. It deliberately ignores later records and the final snapshot. The `checkpoint` option stores temporary per-objective files. Resumption only imports verified, complete rounds.
* `--bits` is a lower limit for replay. The verifier uses at least 704 bits and at least the highest requested search precision or $4\max(l_i,l_\rho)+160$ bits, where the two orders are `li` and `lr`.
* `--receipt` writes a fresh CSV after success. It includes the SHA-256 of each canonical JSON object, with sorted keys and compact separators. The code hash covers the sorted mapping from Python module filenames to their SHA-256 digests. Runtime versions describe the replay environment. These hashes detect differences. They do not authenticate a file’s author.
* `--export` creates fresh tables from verified data. Resource consumption scales with the plan and its coefficients. Use trusted inputs in a scheduled allocation. Python assertions must be active.

The proposal LP solves a sampled problem with a bounded coefficient box and a basis selected by singular-value decomposition. The optimizer uses floating point. `sampled.csv` records LP failures, cutting-plane limits, zero solutions, maximum basis and dimension-link coefficients, and verification outcomes. `skipped` includes pruning and proposals outside the requested improvement threshold. `attempts.csv` records candidates sent for verification. A search that verifies no new bound may still leave a valid unchanged box.

## Replay the historical results

Version 0.1.1 successfully replayed the following chains at 832 bits. We compared each state, input, inequality file and charge endpoint with the earlier package replay. They all agreed. The [receipts](../results/replay.csv) include one starting state per plan and one row per completed round.

| Plan | Rounds | Inequalities | Physical table rows |
|---|---:|---:|---:|
| `t2` | 12 | 1,649 | 96 |
| `t3` | 12 | 1,625 | 98 |
| `t4` | 12 | 1,736 | 98 |
| `t5` | 12 | 1,633 | 101 |
| `t3-five-lines` | 10 | 577 | 21 |
| `t3-lines` | 16 | 1,904 | 53 |
| `t45-pair` | 13 | 1,752 | 71 + 72 |
| **Total** | **87** | **10,876** | **610** |

The original runs occupy a separate research archive, `T2_T5.zip`. Its SHA-256 is `a2bc41817cb9d1cc3382fbc421b7b9d3ccc5d738a8637552c615cd5dac2d628c`. The archive is optional. From the repository root with an installed package and a compute allocation, use fresh directories for each command.

```sh
python scripts/import_snapshot.py T2_T5.zip t2 work/history-t2
imb verify work/history-t2 --against examples/t2.json --bits 832 --expect-rounds 12 --export work/history-t2-tables
python scripts/compare.py t2 work/history-t2-tables
```

The importer reads only the selected JSON files and checks their identities. It makes the old line defaults `exact=true` and `full=false` explicit. For the final three paired rounds it preserves the historical slot indices in `targets.json`. Verification checks that the rank selectors resolve to those indices. Importing and comparing tables do no positivity checks. Of these three commands, only the middle one replays the inequalities.

The comparison script checks round fingerprints, charge intervals, physical sector and rank labels, outward-rounded endpoints and agreement with the fitted decimals. It aggregates the saved separation flags. Recomputing those flags requires residual floors beyond the spectrum export. A new search can pass arithmetic verification while differing from the historical snapshot, even when both searches start from the same plan.

## Regression tests

The tests exercise continuum positivity, current subtraction, thermal tails, borders, coupled dimensions, first and second moments, integer rounding, interrupted runs, rank selection, invalid signs and modification of recorded coefficients. Replacing an upper bound of about 4.836 with 4.5 leaves the integer count unchanged. The checker must still reject it. This catches accidental removal of the arithmetic replay.

The exclusion fixture starts at $c=1.148\pm0.001$ with no nonvacuum scalar below 2. Five verified inequalities lead to a contradiction in the shifted vacuum interval. The WZW search control at $c=1.5\pm0.001$ assumes no scalar below 0.3. It checks the true charge, every promoted rank and each remaining floor against the diagonal $SU(2)_2$ spectrum through three rounds.

`tests/test_models.py` also builds character series for known models, sums each order-three row and tests a mixed polynomial with thermal terms. The cutoffs below refer to total dimension. These are finite numerical controls. They check signs, parity, multiplicities, nulls and normalization. They do not independently certify the analytic remainder used on the infinite domain.

| Kernel | Model | Cutoff | Rows |
|---|---|---:|---:|
| ordinary | Three diagonal Ising copies | 23 | 8 |
| ordinary | Diagonal $SU(2)_2$, including three spin-one currents | 23 | 8 |
| z2 | Three Ising copies, flip one | 23 | 36 |
| zpair | Three Ising copies, flip two together | 23 | 48 |
| pf5 | Order-five compact boson shift times Ising | 27 | 110 |
| so37 | Diagonal $SU(2)_7$ | 34 | 194 |

The last model at $c=7/3$ tests the kernel directly, outside the user-facing charge range. The largest absolute residual in these checks on the test platform was below $2\times10^{-30}$. `tests/fixtures/paired_delta.json` and `lines_count.json` test individual recorded inequalities. They do not establish the earlier state on their own.

## Environment and cost

The original 832-bit replay used CPython 3.12.3, NumPy 1.26.4, SciPy 1.11.4, highspy 1.12.0 and python-flint 0.9.0. [The current pins](../constraints.txt) and the 0.2.1 wheel tests use highspy 1.13.1. In a 25-objective count scan, a weak reference showed that a 1.12.0 model survived until cyclic garbage collection. With 1.13.1 the reference cleared immediately. Peak process memory depends on the sequence of objectives. Some earlier searches used NumPy 2.5.5 and SciPy 1.18.1. Version 0.2 uses the public `highspy` binding for warm solves. With `warm=false`, the solver calls SciPy’s `linprog`. See the [paired comparison and current timings](performance.md). Platform, solver version and thread settings can change the proposals. The replay requires no HiGHS solve. The `highspy_version` on the replay receipt describes the replay environment. The `search.json` inside a new round records the search environment. Old results lack this record.

Approximate elapsed seconds from the original schedules follow. Different allocations had different load and worker counts. A timed replay includes all saved functionals. A search time excludes the second replay.

| Plan | Workers | Search | Replay |
|---|---:|---:|---:|
| T₂, first two rounds | 1 | 23 | 13 |
| T₂–T₅, ordinary, per full plan | 1 | 5,200–6,100 | 790–930 |
| T₃, five labeled inputs | 3 | 1,200 | 330 |
| T₃, thirteen labeled inputs | 3–6 | 3,310 | 1,180 |
| T₄/T₅ paired | 2–3 | 1,145 | 516 |

An early T₃ line run exhausted memory. Use at least 24 GB for five workers on this plan, or decrease the worker count. The simple two-round example fits the supplied two-worker script. The command-line tool caps BLAS threads and uses the CPU allocation visible to the process. The Python API should be called serially in the parent process.
