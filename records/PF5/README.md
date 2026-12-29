# PF₅ tests with incorrect and adjacent input intervals

This experiment differs from the [two-doublet reconstruction](../../data/PF5/). The [full input](inputs/pf5_full.json) assumes $1.14\le c\le1.15$ and a complete spectrum below 10, including spin and multiplicity. A degenerate group keeps a common unknown dimension. The first two doublets initially occupy $[0.11,0.12]$ and $[0.16,0.18]$. Each test changes just one interval. Each witness includes the displacement used in that test.

| Test | Displaced interval | Contradiction | Adjacent check |
|---|---|---|---|
| First doublet | [0.115, 0.116] | Forced upper endpoint below 0.115, [order 31](proof/separation31.json) and [order 45](proof/separation45.json) | [0.114, 0.115](results/adjacent/outcome.csv) |
| Second doublet | [0.162, 0.163] | Forced lower endpoint above 0.163, [order 31](proof/separation_2_31.json) and [order 45](proof/separation_2_45.json) | [0.171, 0.172](results/adjacent2/outcome.csv) |

The adjacent inputs retain the corresponding exact dimensions. These are tests of the specified boxes. They do not exclude alternative spectra outside the assumptions.

## Verify the four single-functional exclusions

From this folder with a Linux CPU allocation and Python 3.12, using an empty work directory, run

```sh
set -eu
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install python-flint==0.9.0
mkdir work
for test in 31 45 _2_31 _2_45
do
    python -B src/pf_proof.py inputs/pf5_full.json "proof/witness$test.json" "work/check$test.json"
    cmp "work/check$test.json" "proof/separation$test.json"
done
```

The verifier uses no optimizer and imports no reference dimensions. For each result, `separation` is a positive lower bound on the discrepancy. The saved [outcomes](results/) also include ordinary fits with progressively shorter lists of prescribed levels, the full correct input at two orders, and a [minimal input](inputs/pf5_minimal.json). Only the four displaced-window exclusions include their complete witnesses here.
