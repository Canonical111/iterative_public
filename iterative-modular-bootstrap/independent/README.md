# Independent modular bootstrap checker

This directory checks saved modular-bootstrap inequalities and the spectrum intervals that follow from them. It has its own mathematical implementation in C++ and standard-library Python. It runs without the search package, HiGHS, NumPy, SciPy, FLINT or Arb.

**Scope.** A successful run establishes a conditional outer bound for the supplied plan. An inconsistency must be re-derived from the proved inequalities to count as an exclusion. A surviving box can still be empty. CFT existence, uniqueness, optimality and the accuracy of fitted inputs remain open.

## Quick start

Use a Linux CPU allocation with Python 3.11 or later, GNU Make, a C++17 compiler, the MPFR development headers and GMP with the C++ interface. The tested environment used Python 3.12.3, GCC 13.3, MPFR 4.2.1 and GMP 6.3.0. The development packages on Ubuntu include `g++`, `make`, `libmpfr-dev` and `libgmp-dev`. No Python dependencies need to be installed.

Run commands from the **parent** of `independent/`. On a compute node, build the arithmetic worker from the inspected source and verify the two-round example.

```sh
make -C independent clean
make -C independent
python3 -B independent/verify.py --plan examples/recorded/plan.json \
  --run examples/recorded --workers 2 --receipt work/demo.csv
make -C independent test
```

The example checks 82 inequalities. On the test host it took about 7 seconds after compilation with two workers. The tests include 26 Python cases, two finite-model checks per modular system, directed interval operations, vacuum and current subtractions, and narrow polynomial and exponential wells. The model tests use truncated sums for compact bosons and level-seven affine characters. They diagnose sign, ordering and normalization mistakes. The continuum and tail arguments used to verify saved inequalities are separate.

For Slurm, submit the wrapper from the same parent. Each job compiles its own private worker. The example uses a fresh output name with the job ID. The defaults request four CPUs and 6 GB. Adapt the partition and wall time to the host.

```sh
sbatch independent/run.sbatch example
sbatch independent/run.sbatch test
sbatch independent/run.sbatch snapshot recordings.zip work/full
```

## Seven historical chains

The separate historical checker bundle includes `recordings.zip`. The T₂ performance bundle contains only the relevant prefix and benchmark runs. From a source checkout you can supply either that file or the original research archive `T2_T5.zip`. The repository itself contains the small example and summary data. The large archives stay outside Git.

```sh
python3 -B independent/snapshot.py recordings.zip work/full --workers 4 --bits 832
```

This command needs a fresh output directory. It rechecks every inequality before comparing the resulting states to the tables. To select a subset, append `--plans t3-lines t45-pair`. The combined `rounds.csv` is written after all selected plans pass. Files for earlier completed plans can remain if a later plan fails. Always check the exit code.

| Plan | Archive case | Prior | Rounds | Inequalities | Physical rows |
|---|---|---|---:|---:|---:|
| `t2` | T2derive | 13 scalars | 12 | 1,649 | 96 |
| `t3` | T3derive | 13 scalars | 12 | 1,625 | 98 |
| `t4` | T4derive | 13 scalars | 12 | 1,736 | 98 |
| `t5` | T5derive | 15 scalars | 12 | 1,633 | 101 |
| `t3-five-lines` | Xshort | 5 labeled scalars | 10 | 577 | 21 |
| `t3-lines` | XlineA | 13 labeled scalars | 16 | 1,904 | 53 |
| `t45-pair` | ZlineA | 20 shared or side-specific inputs | 13 | 1,752 | 71 + 72 |
| **Total** | | | **87** | **10,876** | **610** |

[The 832-bit round receipts](results/rounds.csv) record the independent check. [Coverage by plan](results/coverage.csv) gives the objective counts and domain checks. All bounds and 610 physical table rows agreed. For the strongest T₃ line assumption this includes $1.162077917325749007783595715\le c\le1.162077917332864475423970971$ after outward rounding. These rows include repeated runs and repeated shared ranks.

All seven priors use a scalar half-width of $10^{-5}$. The starting charge intervals are $[1.147,1.149]$ for T₂, $[1.161,1.163]$ for T₃ and $[1.170,1.172]$ for T₄ and T₅. The scalar lists are complete below 2 in each physical sector, except Xshort which uses 0.30. No initial spinning dimensions are supplied. The T₃ line priors assume the proposed $SO(3)_7$ sector labels. The paired run assumes a nonanomalous order-two gauging and shares the even sector. The last three rounds target three twisted spin-four ranks chosen after examining earlier results. The checker validates how those rank names match the historical list positions.

Reference decimals come from fits that already used torus data. Agreement is a consistency check. For example, 18 of the 39 compared **new** T₅ ranks in the paired test miss the chosen fitted values, and 16 of those 18 contain the earlier estimates. Eight misses are in the shared even trace. Such differences concern the input and the comparison data. All 18 were reproduced. The [physical tables](../results/levels.csv) include both input and added ranks. The [summary](../results/summary.csv) counts fitted hits on the new ranks. Extra experiments, branch decompositions, holdouts and the T₁ campaign are outside this replay.

## Check a single run

For a complete recorded chain the default requires the initial state, every declared round and the final state or an explicit terminal contradiction. Always supply the intended plan from a trusted source. The checker will also compare any plan stored inside the run.

```sh
python3 -B independent/verify.py --archive recordings.zip --case XlineA \
  --plan examples/t3-lines.json --workers 4 \
  --receipt work/line-rounds.csv --details work/line-inequalities.csv

python3 -B independent/verify.py --run examples/recorded \
  --plan examples/t2.json --through 2

python3 -B independent/verify.py --run tests/fixtures/empty-scalar \
  --plan tests/fixtures/empty-scalar/plan.json
```

The middle command verifies only a prefix of a longer plan. It deliberately ignores later files and the final snapshot. The last command proves a conditional exclusion from five inequalities. Any failed arithmetic check, unsupported schema or exhausted proof budget returns a nonzero exit code. Treat that as inconclusive. A failed proof never licenses an exclusion.

For new calculations, pass `--run PATH --plan PLAN.json`. Orders 1 through 128 are supported. MPFR precision defaults to 832 bits and can be set from 192 to 4096. Precision or work limits may prevent verification of a correct witness. The current implementation expects one copy per recorded long rank, the version-one ranked format, a nonempty thermal basis with a positive slowest coefficient, and charge strictly between one and two. It does not replay general branching or arbitrary embeddings. The `z2` and `pf5` kernels have model tests only in this release.

## What is independent

* `characters.hpp` constructs fixed-point derivatives through Hermite coefficients and builds the modular transformations directly from trigonometric products and finite Fourier orbits.
* `interval.hpp`, `continuum.hpp` and `tail.hpp` implement outward arithmetic, curvature bounds on a real polynomial enclosure and a new majorant for the full infinite tail. The worker ignores saved grids, active sets, cells, tail radii and numeric margins.
* `check.cpp` checks the supports of known slots, all allowed residual long and chiral sectors, and the objective of each witness. `logic.py` validates the initial bands and independently proves every count, promotion, charge, pair-moment and interval transition with rational arithmetic.
* `records.py` handles data conventions. `verify.py` links the stages. `snapshot.py` checks the historical round summaries, ranks, endpoints, separation flags and comparison tables **after** successful replay. See the [derivation](METHOD.md).

Both checkers necessarily use the same problem, coefficient conventions and saved evidence. They also depend on general-purpose arithmetic software and the correctness of the underlying mathematical assumptions. A shared conceptual mistake remains possible. The computations provide an independent numerical implementation. They have no formal proof-assistant certificate.

## Reading the receipts

Each row binds the incoming state, saved witness batch, successor, original configuration and external plan by SHA-256 of their canonical JSON. The historical importer made two defaults explicit and replaced three positional targets with rank names. `snapshot.py` verifies both forms of the configuration. The worker hash identifies the binary. A different compiler can change that hash. The checker hash covers the eight files named in `verify.ENGINE`. It excludes presentation tables, tests and `snapshot.py`. Hashes identify content without authenticating the sender.

The 87 historical receipts predate version 0.2.1. The current checker hash differs because `verify.py` now interprets absent `hybrid_repair` and `reuse_basis` settings as `false` when comparing pre-0.2 records with a plan. This change affects plan matching only. The current suite includes a regression for both settings.

The 10,876 inequalities comprised 2,324 counts, 4,503 displacements, 140 direct scalar bounds and 3,909 pair moments. There were 1,144,430 finite long-state domain checks and 996,516 short-state domain checks across the witnesses. The seven historical runs had no objective that counts currents alone. Synthetic tests exercise that objective. A historical build with AddressSanitizer and UndefinedBehaviorSanitizer passed the model controls and the 25 Python tests available at the time.

The coverage file sums the per-round elapsed seconds for each plan at the worker count shown. Timings exclude compilation and include the load from other concurrent plans. The aggregate count is over checked inequalities, including any that constrain the same rank several times.

The detailed output reports each objective and a rounded slack estimate for the known-band upper bound. The acceptance test uses the full directed endpoints. `largest_tail` is the largest starting energy of the analytic tail proofs in a round. `long_domains` and `short_domains` count finite channel tests across witnesses. They are unrelated to the number of physical primaries. `models` and `chords` measure work by the interval checker.

Use the documented sources and a trusted build environment. Run the checker on trusted research records with enough disk, memory and CPU. It is designed to catch invalid mathematical evidence and inconsistent data. Use a separate restricted environment for untrusted files.

The input centers and reference data are from Dalimil Mazáč and Zechuan Zheng, [*New irrational 2d CFTs from boundary bootstrap*](https://arxiv.org/abs/2612.41365) and the [companion data](https://github.com/Canonical111/boundary/tree/6cc8ec72a4f6835dd7f71623983b9c11f4e42453/data). The [archive license](../docs/boundary-LICENSE.txt) accompanies those data. The checker is available under the [MIT License](../LICENSE).
