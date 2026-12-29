# Spectrum tables and hypotheses

The [supplementary tables](additional/) cover fourteen more spectra from nine systems. They include [scalar windows](additional/inputs.json), [ordered local ranks](additional/ordered.csv) and [finite-spin twist bounds](additional/finite_twists.csv). The five manuscript results have their own [summary](summary.csv).

[Latest bounds](summary.csv) · [Paper endpoints](../paper/v1/endpoints.csv) · [Paper inputs](../paper/v1/assumptions.csv) · [Exact scalar intervals](input_windows.csv) · [Additional sufficient assumptions](../records/T2-T5/physical_inputs.csv)

All dimensions are bulk Virasoro primary dimensions $\Delta=h+\bar h$. The spin is $J=h-\bar h$ and the twist is $\Delta-|J|$. The vacuum is excluded from primary counts. A scalar counts once and a nonzero absolute spin represents both orientations. Degenerate copies count separately.

We assume a compact unitary bosonic theory with one vacuum, $c_L=c_R=c$, nonnegative integer Virasoro multiplicities, integral local spins and parity acting compatibly with the specified symmetry sectors. The input intervals for the different tests are alternatives. In the paired theory the parent and gauged conditions for one test apply together. The candidate spectra informed the choices of central charge ranges and cuts.

## How to read a spectrum

- [T₁](T1/) uses separate ranks within each charge and absolute spin. [PF₅](PF5/) uses a separate control calculation with rational reference data.
- The T₂–T₅ files `spectrum.csv` order all required local primary dimensions at fixed absolute `J`, starting with `rank=1`. `lower` and `upper` are enclosing endpoints. The order refers to the combined physical spectrum after taking all local sectors into account.
- `promoted=True` identifies a copy explicitly represented in the ordinary refinement. A finite upper bound from an integer count can require a rank even when its dimension is too close to the chiral endpoint to represent it as a long character. Such ranks are included too.
- `complete=True` indicates that the upper endpoint is below the floor for an additional rank at this spin. `separated=True` also requires separation from neighboring ranks. Overlap alone implies neither equality nor degeneracy.
- `step` indexes the particular spectrum export. For the direct symmetry calculation and subsequent exchanges use [terminal.csv](../records/T2-T5/terminal.csv) and the exchange histories. A count in a direct calculation and a count after combining constraints need not coincide.
- The `Tn_cutoffs.csv` files bound the *minimum twist* over all spins up to `max_spin`. They compare with $(c-1)/12$ and list possible minimizing spins. They do not impose a maximum dimension or prove a global twist gap.
- A blank upper endpoint in an auxiliary sector file gives only a lower floor for a potential additional copy. Never count that row as an observed primary. Do not concatenate the symmetry and ordinary tables. They are projections of the same spectrum.

Quoted intervals can be strongly correlated. Independent choices of their endpoints need not solve the equations. When separate branches survive, retain the hypotheses of each branch together with its bounds.

## T₁

Assume a nonanomalous internal ℤ₂ whose gauging preserves the torus partition function. One route assumes $1<c\le1.120$ and no nonidentity scalar below 0.05. It uses the additional tests [near one](../records/T1/edge/unitarity.md). Another assumes $1.115\le c\le1.119$ and at most four scalars below 0.80. Both lead to the [T₁ spectrum](T1/).

## T₂

Take $1.147\le c\le1.149$ with one scalar in each of the thirteen `fit` intervals and no other scalar below 2. No internal symmetry is imposed. The centers are the `Delta_work` entries for C148 in [the companion data](https://github.com/Canonical111/boundary/blob/6cc8ec72a4f6835dd7f71623983b9c11f4e42453/data/relevant_scalars.csv). The radius $10^{-5}$ is a chosen tolerance. The fits include torus information.

The [T₂ spectrum](T2/spectrum.csv) includes 301 tracked ranks and 44 further required positions. The endpoints for the first scalar remain at the chosen input. Direct rounds 22–62 leave the bounds on $c$ unchanged. Separate endpoint tests improve them slightly. A possible unidentified symmetry is one hypothesis about this plateau. Neither isolation nor a missing symmetry has been established.

## T₃

Assume topological lines forming the integer-spin part of $\mathrm{SU}(2)_7$. The sixteen traces have labels $(a,b)$ with $a,b=0,1,2,3$. Local primaries lie in the four diagonal sectors. Parity pairs $(a,b,J)$ with $(b,a,-J)$. Sector codes 1, 2, 3 and 4 denote the diagonal labels 0, 3, 1 and 2, respectively. A singlet is a nonidentity scalar in the $(0,0)$ sector.

In the [paper](../paper/v1/assumptions.csv), one input allows at most one singlet below 2 for $1<c\le1.163$. The [subsequent interval tests](../records/T2-T5/one_zoom.csv) extend this particular sufficient condition to $1<c\le1.167$. This change does not extend the separate 13-scalar assumption. The bound forces a singlet near 1.16562, with no individual dimension supplied.

The [T₃ physical ranks](T3/spectrum.csv) combine ordinary and line-resolved torus constraints. The [exchange history](../records/T2-T5/X_shared_history.csv) starts at the round-37 state used in the draft, then records seven exchanges. `X` in these record names denotes the T₃ system. It has no relation to T₁'s twisted sector.

## T₄ and its gauging T₅

The theories share the invariant sector $E$. Their spectra are $E+O$ and $E+\widetilde E$, with independent $O$ and $\widetilde E$. Sector codes in the graded record are 1, −1 and 3, respectively, for $E,O,\widetilde E$. The half-integer defect sector is absent from both physical spectra. Parity pairs opposite spins within each sector.

Take $1.170\le c\le1.172$. In each theory choose one of the following prescriptions, using the same choice on both sides. The [windows](input_windows.csv) presuppose no individual charge assignments.

1. Use the two `fit` intervals of radius $10^{-5}$, complete below 0.145. Require one scalar in $[0.145,0.16)$.
2. Use the three `rounded` intervals of radius $10^{-4}$, complete below 0.16.

Both require at most one additional scalar in $[0.16,0.28)$ in each theory. Shared input windows need not describe a single shared even copy before branching. The [successive implications](../records/T2-T5/pair_first.csv) explain how the starting conditions lead to the later computation. The [exchange history](../records/T2-T5/Z_shared_history.csv) starts at graded round 38 and records six exchanges. See [the parent](T4/spectrum.csv) and [its gauging](T5/spectrum.csv).

## Relation to the solver

The solver's examples predate the reduced-input and large-order studies. The [records](../records/) document these extensions. Running an example plan without its branch history and transferred inequalities need not reproduce an endpoint in this directory.
