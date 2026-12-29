# Ordinary-torus search and verification

In a modular bootstrap round, each optimization asks one question about a fixed outer region. For example, it may seek an upper bound on the central charge or on the number of primaries below a trial dimension at spin two. HiGHS proposes a linear functional using doubles. The proposal affects an interval only after an arithmetic check on the entire allowed spectrum.

Two optional changes affect this search. Both default to `true` from version 0.2. Set them in `common` or in individual rounds. A historical round without these fields is interpreted as having both off, including when the run is continued. Fresh rounds use current defaults unless overridden.

| Setting | When it applies | Effect |
|---|---|---|
| `hybrid_repair` | Ordinary moves, direct dimension bounds and pair moments | Try the unmodified vector, then estimate a correction if its sign test fails. Counts and line systems use the existing schedule. |
| `reuse_basis` | Ordinary, ungauged, `warm=true` and `full=true` | Start each objective with a basis from a neutral LP or a previous count in the same channel. |

The generic default is `full=false`. In a reduced space the projection depends on the objective, so the code logs why it skipped reuse. The setting `warm` controls whether the model is retained between cutting iterations **within** a single objective. All timings below keep this option on.

## Thermal correction

The first thermal row at inverse temperature $\mu$ contributes per orientation

$$
e^{-\mu u}-\frac{2\pi}{\mu}e^{-4\pi^2u/\mu}.
$$

Here $u=\Delta+(1-c)/12$ as in [the modular equations](method.md). The field `fee` in an accepted record is the proposed increase of the weight on this row. Zero indicates that the raw functional passed. Corrected coefficients are saved as exact rational numbers or as the exact binary values of the stored floating-point numbers.

When the slow weight is positive the algorithm checks the raw vector first. If necessary it builds the local response to an increase of that weight, including spin multiplicities and the null subtraction of a short character. It compares the Bernstein coefficients of the lower polynomial and the response at a common degree. A negative coefficient $a$ paired with a positive response coefficient $b$ requests an increase of at least $-a/b$ for that polynomial. Subdivision can reduce the request. The largest request over cells plus a small padding proposes the correction. A nonpositive initial weight requires a small positive starting value for the estimate. Its tail can be large. Inconclusive estimates, including an exhausted cell budget, allow the previous schedule of trial corrections.

A correction also changes the contributions of the vacuum and all known operators. Arb evaluates the full shifted functional, including the continuum, short characters and infinite tail. If the resulting objective bound is too weak the proposal is discarded. The response estimate alone can never supply an interval bound.

## Simplex starts and omitted constraints

For a fixed state in the full space, the variable definitions, objective costs, column bounds and global row coefficients agree across LPs. A neutral LP sets all known-band right sides to zero with the usual positive grid margin. Each worker inherits row identifiers and statuses, builds a fresh model, and supplies the right sides for the requested objective.

* Keep every nonbasic row of the seed and all band endpoints. A row with a basic slack can be omitted with its slack. After each solve test all omitted band nodes on the original mesh and insert any violated by more than the search tolerance $10^{-7}$. The remaining dense grid, local cuts and polishing still apply.
* For counts, cache the previous basis separately for each sign in one channel. Identify local rows by physical offset above the floor, then rebuild their right sides at the next border. Upper counts include the border and lower counts use the strict interior. Drop objective-dependent polishing cuts. Changing the channel or rebuilding the state clears these caches.
* If the neutral solve fails, keep cold starts. If a shared solve fails, reaches the cutting limit or rejects the imported basis, retry without it. HiGHS can also complete an imported basis silently. The solver compares row and column statuses immediately after import. This comparison cannot detect internal changes later in the solve.
* Different bases can produce different valid functionals. Small endpoint shifts can affect later rank promotions. Timings on a common input and comparisons of evolving intervals address different questions.

## Records and replay

The following files are written in each new round.

| File | Contents |
|---|---|
| `search.json` | Hashes of the search modules, state and configuration, package and library versions, CPU model, load averages, worker count, and the status of the neutral solve. |
| `sampled.csv` | One row per objective. `start` is the initial strategy. `basis_changes` counts changed import statuses, with an empty entry if unavailable. `first_pivots` and `retry_pivots` cover the first LP call on each attempt. `retry_reason` and `cache_error` preserve failures even when the final result is `ok`. The final LP status and verification outcome are separate. |
| `attempts.csv` | Each candidate that reached the arithmetic stage, including rejected ones. `repair_route` lists the tested vectors in order. `raw`, `sweep` and `schedule` designate the original, estimated and scheduled trials. `repair_error` records an inconclusive estimate. |
| `proved.json`, `new.json` | The accepted inequality batch and the resulting outer intervals. These and their physical inputs are what the checkers examine. |

The built-in Arb replay reassembles the functionals with a second formula, recomputes the exact successor and compares it with the saved one. It shares sign, tail and update routines with the search. The separate C++/MPFR and Python [checker](../independent/README.md) independently constructs enclosures and checks that the stored successor follows from the inequalities. It hashes that supplied state. Agreement of the hashes identifies the state the two implementations checked. Neither replay requires optimization or establishes the existence of a CFT.

## Memory control

The previous highspy 1.12.0 binding kept a model alive until cyclic garbage collection. In the same 25-objective spin-five count scan with version 0.2.1, peak process RSS was 1,232,168 KiB with that binding and 260,028 KiB with highspy 1.13.1. Three of the old models were still live when the scan ended, versus zero with the new binding. Each scan produced seven accepted inequalities. This is a process-level measurement for that workload. The [pinned environment](../constraints.txt) now uses 1.13.1.

## T₂ fixed-input comparison

We used [the ordinary T₂ hypotheses](../examples/t2.json) throughout. In addition to the [general assumptions](method.md), take $c$ in $[1.147,1.149]$, exactly one scalar in each of thirteen windows of half-width $10^{-5}$, no other scalar below 2 and no spinning input. We used no extra symmetry lines.

**Basis reuse.** With the hybrid correction on both sides, the median round took 206.41 seconds with separate starts and 59.55 seconds with a shared basis. That is about 3.5× on this input. The paired ratios were 3.57×, 3.47×, 3.82×. Reuse cut simplex pivots by 80.4%, including the neutral solve.

All settings start from the historical round-11 state with 93 required nonvacuum ranks. Each solves the same 540 objectives at orders (37, 27) in version 0.2.1. The workers used the [pinned environment](../constraints.txt), one thread per LP, and a common twelve-worker allocation on a shared node. Schedule uses the old trial increases with sharing off. Hybrid changes only the correction. Reuse adds basis sharing to Hybrid.

| Fixed round | Schedule | Hybrid | Reuse |
|---|---:|---:|---:|
| Median search wall seconds | 229.90 | 206.41 | 59.55 |
| Fastest search | 149.29 | 181.95 | 47.58 |
| Slowest search | 239.07 | 243.15 | 68.12 |
| HiGHS CPU seconds | 2,109.0 | 1,598.2 | 452.9 |
| Share of task CPU in HiGHS | 91.1% | 89.9% | 63.3% |
| Candidate check CPU seconds | 148.6 | 131.8 | 189.3 |
| Other task CPU seconds | 58.2 | 47.2 | 73.8 |
| Simplex pivots | 2,550,066 | 2,550,066 | 499,233 |
| HiGHS calls including cuts | 7,482 | 7,482 | 5,936 |
| Eligible candidates | 251 | 251 | 251 |
| Candidate trials | 253 | 261 | 260 |
| Accepted inequalities | 218 | 218 | 218 |
| 704-bit Arb replay wall seconds | 26.34 | 30.04 | 27.11 |
| 1,024-bit MPFR replay wall seconds | 27.61 | 29.83 | 28.44 |

Each setting ran once in each execution position across three uninstrumented repeats. Search covers setup, LP solves, initial arithmetic checks, updates and file writes. CPU seconds sum over timed tasks and the parent's neutral HiGHS calls in one extra profiled run per setting. Other parent work contributes only to wall time. Adding the individual replay times to the search medians gives an estimated 2.31× combined speedup between Hybrid and Reuse. The elapsed and CPU times depend on load. Pivot counts are more reproducible.

All repetitions reproduced the batch and state hashes of their corresponding profiled search. All three settings certified the same 218 targets, including signs and count borders, and ended with 96 required nonvacuum ranks and identical residual floors. The lower bound on $c$ weakened by 1.699e-11 with Reuse. The upper endpoint was unchanged.

Across the twelve measured searches there were 2,160 shared starts, 0 imports with changed statuses, 0 neutral failures, 0 cold retries, 0 cache errors and 0 unresolved LP outcomes. Inspect [timings](../results/acceleration_timing.csv), [correction trials](../results/acceleration_corrections.csv) and [start and environment records](../results/acceleration_environment.csv). `trace=True` denotes the instrumented run. Times are in seconds. Endpoint approximations in the timing table use nearest rounding.

### Isolating the thermal correction

Schedule and Hybrid produced identical LP costs, cutting step counts and pivot totals. Their HiGHS CPU times still differed. We therefore timed the corrections again without LP work. We regenerated each of the 226 eligible non-count vectors, then timed both policies on the same worker and vector four times each, alternating order. The mean total over a pass was 66.66 CPU seconds for Schedule and 76.12 for Hybrid, a Schedule-to-Hybrid ratio of 0.876. The corresponding sums of per-vector medians were 66.65 and 76.11 CPU seconds. These figures include candidate checks and exclude LP work, file I/O and replay. Weak candidates can fail before the continuum test. Accepted candidates must pass every check. All accepted witnesses matched their respective full runs.

The lower endpoint of $c$ improved by 3.0578e-07 with Schedule and 3.7924e-07 with Hybrid. Both left the upper endpoint unchanged. Hybrid used 14.2% more CPU time for the paired checks and improved the lower endpoint 24.0% more. We retain Hybrid for the tighter bound on this input. Basis reuse accounts for the measured search speedup. This one-round gain is distinct from the width of the final interval.

## Two fresh T₂ chains

Both searches begin with the thirteen original scalar windows. Each uses its own bounds as the next input. Hybrid used six workers, Reuse two. The searches overlapped other jobs. Use these runs to compare the intervals, with the fixed-input experiment above for timing.

| Twelve rounds | Hybrid | Reuse |
|---|---:|---:|
| Objectives | 4,134 | 4,134 |
| Verified inequalities | 1,694 | 1,694 |
| Neutral or count starts | 0 | 4,134 |
| Starts with changed statuses | 0 | 0 |
| Cold retries | 0 | 0 |
| Required nonvacuum ranks | 104 | 104 |
| New ranks | 91 | 91 |
| New ranks separated | 18 | 18 |
| Fitted comparison levels inside | 59 | 59 |
| Width of $c$ | 0.00006621193771272572995202068561 | 0.00006621195217031985922164401457 |

The [round table](../results/acceleration_chains.csv) uses outward-rounded physical endpoints. The accelerated result is 1.14808321361086 ≤ c ≤ 1.14814942556304. All 104 corresponding physical intervals overlap. The largest absolute endpoint difference in Δ is 1.6245e-05. The change in $c$ width from Hybrid to Reuse is +1.446e-11. A rank counts multiplicity, including a parity pair at positive spin. A separated rank lies strictly apart from its neighbors and the residual spectrum **within the same spin channel**. The thirteen inputs and the 59 comparison values come from the same torus-informed fit. This comparison tests consistency.

The [historical calculation](results.md) used the same hypotheses and tracked 96 ranks. None of the 8 extra ranks is separated. The new $c$ interval lies inside the previous one and is 0.23% narrower. These changes do not establish new isolated states.

All 96 direct dimension proposals across both chains missed the improvement threshold. Each cost more than one. The hybrid comparison therefore covers moves and pair moments. A separate synthetic dimension test forced the correction and passed both arithmetic checks without tightening any interval. Counts used scheduled corrections. Reuse certified 1306 raw and 81 sweep-corrected non-count vectors, with 0 accepted through the scheduled fallback.

We checked every fresh transition with the built-in 704-bit Arb replay and the separate 832-bit MPFR implementation. The two-worker search requested 8 GB and reached 458 MiB of job-level peak memory by the end of the final search step. The default two-worker run took 17.7 minutes for search, 10.7 for the Arb replay and run overhead, and 7.7 for the MPFR audit. Peak job memory including both replays was 458 MiB. Larger plans can require more.

The first two ordinary rounds of T₃, T₄ and T₅ passed both checks with 82, 85 and 87 inequalities respectively. These controls do not measure a speedup for line kernels.
