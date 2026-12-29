# Can one calculation distinguish T₁ and PF₅?

This example uses a common nonanomalous ℤ₂ with independent odd and projected twisted spectra. It does not impose T₁ self-gauging or the full PF₅ ℤ₅ structure. In particular PF₅ would be removed by requiring only two scalar copies below 0.20. Its two lowest dimensions each carry two copies.

Take $1.115\le c\le1.145$. In each of the untwisted odd, untwisted even and projected twisted sectors there are two nonvacuum scalars below 0.50. The six positions in the input are ordered $O_1,E_1,E_2,O_2,\widetilde E_1,\widetilde E_2$. Each center has radius 0.001. [Assignment A](inputs/a618.json) is T₁-like and [assignment B](inputs/b618.json) is PF₅-like. The two known spectra informed these choices.

- **One broad box.** The [enclosing input](inputs/hull18.json) keeps the entire interval for $c$ after 18 rounds. This leaves the region between the candidates unresolved.
- **Discrete alternatives.** For each position choose its A or B window independently. The [64 rows](mixtures.csv) encode these choices in six bits, in the same order. The 62 mixed assignments are excluded. The surviving outer bounds are $[1.117525262167689,1.117525262168906]$ and $[1.142854813647139,1.142859565469709]$. Keep them separate.
- **Connected path.** Move all centers with one common interpolation parameter, retaining independent uncertainty within each box. [Sixteen overlapping boxes](connected_boxes.csv) cover the path. [Fourteen interior boxes](linear.csv) are excluded. A gap in the charge projection appears at round 9. This tests the stated path only. It does not exclude the corresponding charges elsewhere in the broad box.

The [trajectory](trajectory.csv) retains the two endpoints, intermediate rounds and controls. A status of `outer` indicates a surviving enclosure. Open cases supply no existence proof. See [contradictions](contradictions.csv) and [comparisons](comparisons.csv) for recorded exclusions and checks against reference intervals.
