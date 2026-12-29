# Reconstructing 2D CFT Spectra with the Iterative Modular Bootstrap

**Zechuan Zheng** · Code and numerical records for the manuscript.

How much of a two-dimensional spectrum follows from the torus partition function? A primary contributes an integer number of copies of a Virasoro character. Upper and lower bounds on a count can therefore fix the count exactly. Each required copy then enters the next optimization with unit weight and an unknown dimension. Repeating this process narrows dimension intervals and can force additional primaries.

These bounds are **necessary conditions** for theories satisfying the indicated inputs. They do not establish existence or uniqueness. The five candidates in the manuscript and their proposed symmetries come from [Mazáč and Zheng](https://arxiv.org/abs/2612.41365).

The release covers **19 local spectra**. The five manuscript results appear below. [Fourteen supplementary spectra](data/additional/) come from nine more systems of modular equations. A parent and its gauging share a central charge and some primary levels. The supplementary table includes the hypotheses, full dimension bounds, rank counts and finite-spin twist bounds.

## Which results to use

[The manuscript tables](paper/) reproduce the frozen draft. [The latest endpoints](data/summary.csv) and the linked spectrum files include subsequent checked refinements. The two sets have separate inputs to the table generator. The latest export is identified in [snapshot.json](snapshot.json).

| Local spectrum | Internal symmetry imposed | Central charge | Lowest scalar dimension | Required local ranks |
|---|---|---:|---:|---:|
| [T₁](data/T1/) | Self-gauging under ℤ₂ | 1.1175252621683089767125983176249243(41) | 0.08947065101869387857268310191396(12) | 516 |
| [T₂](data/T2/spectrum.csv) | None | 1.148117(34) | 0.065970(11) | 345 |
| [T₃](data/T3/spectrum.csv) | SO(3)₇ lines | 1.16207791732924(14) | 0.078077436527534(27) | 399 |
| [T₄](data/T4/spectrum.csv) | ℤ₂ parent | 1.17135451945(59) | 0.0893253957(9) | 444 |
| [T₅](data/T5/spectrum.csv) | ℤ₂ gauging of T₄ | 1.17135451945(59) | 0.05491246536(14) | 449 |

Parentheses give an outward-rounded radius in units of the final digit. Each nonzero-spin rank counts a pair of opposite spins once. Ranks can overlap, coincide or be known only through counts. The last column gives the length of the required list across all covered spins. Completeness depends on the dimension and spin. T₂ retains its input interval for the first scalar. T₅ denotes $\widehat{\mathcal T}_4$ in the paper. The common central charge of the pair follows from the assumed gauging.

[Assumptions and conventions](data/) · [Figure 1](data/T1/figure/T1_spin_twist.pdf) · [Higher-genus and sphere crossing](higher-genus/) · [PF₅ control](data/PF5/) · [Branching and verification records](records/)

## Start with the small checks

From the repository root with Python 3.12 or later, run

```sh
python3 -B tools/check.py
python3 -B tools/tables.py --out /tmp/imb-tables
python3 -B tools/browse.py spectra.html
```

The first command verifies file digests and checks recorded counts, bounds and table rounding. The second produces LaTeX rows and CSVs, keeping the paper and latest numbers separate. The third creates an offline reader for all 19 spectra. Open `spectra.html` in a browser and select a spectrum and spin. These commands use the standard library and do not solve a bootstrap problem. Use decimal strings or arbitrary precision when working with the tables. A spreadsheet can silently collapse the narrowest intervals.

## Replaying numerical work

- [Solver](iterative-modular-bootstrap/) contains the unchanged numerical code from version 0.2.1, commit `c570bdb5f6ce4f259559a4bb3409de4cefc2ff7a`. It includes a short recorded example, seven example plans, the Python verifier and a separate [MPFR checker](iterative-modular-bootstrap/independent/). These examples use earlier hypotheses. For the paper's exact assumptions see [Table 2](paper/v1/assumptions.csv) and the [input windows](data/input_windows.csv).
- [Higher-genus record](higher-genus/) provides the compact inputs, functionals and replay code for the T₁ OPE calculation. It uses the round-70 torus state. The earlier fitted OPE values are read only in the comparison step.
- [PF₅](records/PF5/) includes four directly checkable exclusion examples and adjacent control results. The [two-candidate test](records/two-candidates/) uses a different symmetry assumption.
- [Figure 1](data/T1/figure/) includes the Wolfram source, input tables and file hashes.
- The [remaining modular records](records/) include coverage, endpoints, recorded precision, hashes and selected examples. The full search directories and large collections of modular functionals are omitted. A digest identifies a particular input or result. It cannot verify an omitted inequality on its own.

To run the included example with a Linux CPU allocation, use a fresh virtual environment and the solver's pinned versions.

```sh
cd iterative-modular-bootstrap
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -c constraints.txt .
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
imb verify examples/recorded --against examples/t2.json --expect-rounds 2 --export work/replayed
make -C independent
python -B independent/verify.py --run examples/recorded --plan examples/recorded/plan.json
```

The last two commands require a C++17 compiler and GMP and MPFR development headers. See [performance](iterative-modular-bootstrap/docs/performance.md) for the conditions under which basis reuse was tested.

## License and attribution

The code, numerical records and documentation in this release are available under the [MIT License](LICENSE). The solver and its independent checker carry a [copy of the license](iterative-modular-bootstrap/LICENSE).

Please cite the manuscript using [CITATION.cff](CITATION.cff). The boundary study and its [data](https://github.com/Canonical111/boundary/tree/6cc8ec72a4f6835dd7f71623983b9c11f4e42453) are by Dalimil Mazáč and Zechuan Zheng. Their license notices accompany the reused data in [the solver](iterative-modular-bootstrap/docs/boundary-LICENSE.txt) and [the OPE inputs](higher-genus/inputs/LICENSE).

The author used GPT-6.3 Astra and Claude Opus 5.6 to develop and test numerical methods, run calculations, analyze results and help prepare the manuscript. The author takes responsibility for the work.
