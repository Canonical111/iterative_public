# Numerical records

The compact release gives the conditions, outcomes and provenance for the calculations. The complete campaign contains much larger collections of proposed functionals and search states. Only the examples identified below have their numerical replay inputs here. The [file checks](../tools/check.py) use stored intervals, counts and hashes.

## T₁ coverage

The wide charge assumption is covered by the following overlapping ranges. In all five rows the scalar gap is at least 0.05, with the parity, unitarity and self-gauging assumptions in [the data guide](../data/).

| Range of $c$ | Reproduction record |
|---|---|
| $(1,1.010]$ | [Torus and current test](T1/coverage/606019/steps.csv), [mixed sphere cases](T1/coverage/606027/sphere.csv) and [separate checks](T1/independent/response.csv) |
| $[1.010,1.115]$ | [Torus exclusions](T1/coverage/605889/steps.csv) |
| $[1.115,1.117]$ | [First gap ≥ 0.089](T1/coverage/605522/coverage.csv) and [extra cases for the 0.05 floor](T1/coverage/605632/coverage.csv) |
| $[1.117,1.119]$ | [Weak-gap cases](T1/coverage/605562/coverage.csv), [integer branching](T1/coverage/604871/coverage.csv) and [the surviving input](T1/coverage/605152/coverage.csv) |
| $[1.119,1.120]$ | [Upper interval exclusions](T1/coverage/606086/steps.csv) |

The closed endpoint $c=1$ in the coverage files is a one-sided enclosure for the $c>1$ characters. No exclusion of physical $c=1$ CFTs follows. The small-$c$ test additionally uses [unitarity for a spin-one current](T1/edge/unitarity.md). The last eight cases have a nearly chiral vector and a light odd scalar. Their mixed four-point functions are incompatible with crossing. The [proof of the sphere criterion](T1/edge/sphere.tex) is standalone LaTeX. Run `latexmk -pdf -synctex=1 sphere.tex` from its directory. [Rational margins](T1/edge/sphere.json) and the [current calculation](T1/edge/current_check.json) accompany it.

From the repository root, `python3.12 -B records/T1/edge/verify.py` checks the rational current and sphere calculations against the eight saved torus states. The small helper module extracts the original state readers and table writers. The test assumes the supplied states and does not replay the earlier torus search.

An alternative assumption on $[1.115,1.119]$ allows at most four nonidentity scalars below 0.80. It need not be imposed along with the first-gap hypothesis. The [additional fifth-gap cases](T1/coverage/7011/coverage.csv) complete its lower subinterval. The [unbranched comparison](T1/control.csv) instead uses a first gap of 0.089 on $[1.117,1.119]$. At round 18 both runs retain that entire range of $c$. The scalar upper bounds are 0.589 on the ordinary torus and 0.354 with self-gauging.

### A single integer split

In the example from Appendix A, the relevant branch of [the entering state](T1/branch/joined.json) has two pairs in the half-integer defect channel at $|J|=3/2$ below 2.10. Each dimension is initially in $[1.560349,1.666386]$. The serialized entries use millionths and twice the spin. Row `f09` of [stages.csv](T1/branch/stages.csv) splits on the number below 1.59. Two cases have [negative upper bounds](T1/branch/605560_f09.csv) on nonnegative counts. [The surviving case](T1/branch/fresh.json) requires one dimension on either side. The cut is included in the closed enclosures.

[The small witness file](T1/branch/f09.gz) is gzip-compressed JSON Lines. Each line holds one case and its certificates. [Coverage](T1/branch/coverage.csv) records the 960-bit replay. The historical branch driver and its entire parent calculation are outside this compact distribution.

For later iterations see [the round-70 records](T1/round70/) and the [subsequent T₁ index](../data/T1/output/index.csv). Each row of the latter gives the previous and resulting state hashes, batch hash, derivative orders and recorded check precision. Rows from different continuations need not form a single chronological chain.

## T₂–T₅

Start with [the final local counts](T2-T5/terminal.csv). A lower count may force more ranks than those explicitly placed in a new optimization. For T₂, [the direct history](T2-T5/T2_steps.csv), [endpoint tests](T2-T5/T2_tips.csv), [width study](T2-T5/T2_uniform.csv) and [spacing test](T2-T5/T2_variance_sum.csv) answer different questions. The width study changes the input tolerance. The spacing test constrains the two lowest dimensions at each of spins 4 and 5 with both positions free.

For T₃, [one_windows.csv](T2-T5/one_windows.csv) tests the one-singlet condition and [one_zoom.csv](T2-T5/one_zoom.csv) subdivides part of its wider range. [singlet_windows.csv](T2-T5/singlet_windows.csv) is the distinct invariant gap test. Open branches remain possible in these records. The [physical inputs](T2-T5/physical_inputs.csv) use the same identifier for conditions that have to be combined. The [paired list](T2-T5/pair_first.csv) records the stages at which one set of hypotheses implies another. Transferring the stronger constraints through these implications is necessary for the quoted precision.

The `X` and `Z` prefixes mean T₃ and the T₄–T₅ pair. The files ending in `_steps.csv` and `_replays.csv` describe the direct graded continuation. The `_shared_history.csv` and `_shared_checks.csv` files describe alternating updates of the ordinary and symmetry-resolved problems. The same ordered rank is constrained in both representations. `_sectors.csv` also contains lower-only rows. The physical tables in [data](../data/) retain only required ranks and incorporate the remaining input intervals. The MPFR checks apply to the proposed inequalities. Combining orders and counts is a separate logical step.

## Controls, performance and scope

The [solver variants](solver-variants/) document the one-sided endpoint tests and changes to the high-order T₁ checker separately from the original solver.

The archived symmetry-resolved states also contain [121 T₃ defect ranks](T2-T5/X_defect.csv) and [63 defect ranks shared by the parent and its gauging](T2-T5/Z_defect.csv). These are listed separately from local operators. The spin is given exactly. T₃ trace labels are the ordered pair for positive spin, with the transposed pair at negative spin. Rank starts at one within each sector and spin. The endpoint columns convert the archived shifted dimensions to physical dimensions by subtracting the opposite vacuum endpoint and rounding outward.

- [PF₅ reconstruction](../data/PF5/) and [four standalone exclusion replays](PF5/)
- [Two-candidate integer branching](two-candidates/)
- [Twelve-round timing breakdown](timing/profile.csv) and [totals](timing/profile_totals.csv). The six-worker T₂ timing run recorded 56,277 LP calls in about 1,033 seconds of wall time. LP, initial verification and overhead columns are cumulative CPU seconds. A subsequent higher-precision replay was timed separately. This measures one configuration.
- [LP counts](timing/lp_counts.csv) cover a separate selection of 113 T₂–T₅ records. In each histogram the key is the zero-based index of the last LP call and the value counts successful search rows at that index. Sum `(index + 1) × frequency` over the histograms to obtain 2,263,524 calls in 190,286 rows. Byte-identical logs and unsuccessful rows were omitted. This is a count of computations, not of independent exclusion results.
- [Higher-genus replay](../higher-genus/) uses saved sphere and genus-two functionals and a separate set of torus inputs.
- [The solver's short examples](../iterative-modular-bootstrap/examples/) include directly replayable records. The large branch and exchange campaigns have summary records only.
