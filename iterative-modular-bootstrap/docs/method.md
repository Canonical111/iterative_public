# One round of the modular bootstrap

Assume a compact unitary bosonic two-dimensional CFT with one vacuum, $1<c_L=c_R=c<2$, integer bulk spins, parity, nonnegative integer multiplicities and invariance under the full modular group. We impose no positive twist gap. A spin-zero slot counts one copy. At positive absolute spin, a slot counts a parity pair. Different slots can have equal dimensions.

## Linear functionals

Let $\tau=x+iy$, $\Delta=h+\bar h$, $J=h-\bar h$, $v=(1-c)/12$ and $u=\Delta+v$. In the reduced trace $\widehat Z=\sqrt y\,|\eta(\tau)|^2 Z$ a long primary contributes

$$
K_{\Delta,J}=\sqrt y\,\exp(-2\pi y u+2\pi i x J).
$$

Sum the two orientations at nonzero spin. With $q=\exp(2\pi i\tau)$ the vacuum also needs the factors $1-q$ and $1-\bar q$. A chiral current at $\Delta=|J|$ needs a single null subtraction. In particular a spin-one pair has two scalar nulls. A gap on scalars alone permits spin-one fields.

For the invariant trace, take a linear combination of the following rows per orientation. Write $P_n(x)=e^{-x/2}L_n^{-1/2}(x)$.

| Expansion | Row | Selection rule |
|---|---|---|
| $i$ | $P_n(2\pi(u+J))P_m(2\pi(u-J))$ | $n+m$ odd, through `li` |
| $\rho=e^{2\pi i/3}$ | $(-1)^J P_n(\sqrt3\pi(u+J)) P_m(\sqrt3\pi(u-J))$ | $n-m$ nonzero modulo three, through total order `lr` |
| Imaginary axis | $\exp(-\mu u)-(2\pi/\mu)\exp(-4\pi^2u/\mu)$ | $0<\mu<2\pi$ |

`weights` lists the $i$ rows first, then the $\rho$ rows, ordered by increasing $n+m$ and then increasing $m$, with $n\ge m$. The thermal coefficients come last, in the order of `heat`. The supplied plans use seven inverse temperatures. The slowest exponential has a strictly positive coefficient and eventually dominates every other term. With lines, modular transformations mix traces. The five lists in `use` choose independent or redundant projected rows for two phases at $i$ and three at $\rho$. The corresponding family module specifies `rows`, `matrix`, parity and thermal multiplicities.

## From a count to a dimension interval

1. Include one required long copy for each supplied scalar band, plus the vacuum. Initialize the shifted box as $u_i\in[v_{\min}+\Delta_i^-,v_{\max}+\Delta_i^+]$. With `coupled` enabled, the LP may add $\sum_i\lambda_i(u_i-v-\Delta_i)=0$. The verifier bounds each signed correction over the explicit band. With `coupled` disabled, search uses the looser independent shifted intervals.
2. Let $K$ be the sum of known crossing vectors. The residual sum under a linear functional $F$ is $-F(K)$. Require $F\ge1$ on the target channel through shifted energy $b$ and $F\ge0$ elsewhere in the unknown spectrum. A uniform upper bound $U$ on $-F(K)$ implies $N(u\le b)\le\lfloor U\rfloor$.
3. Independently require $F\ge-1$ below $b$ and $F\ge0$ from $b$ onward and in other channels. An upper bound $V$ then gives $N(u<b)\ge-\lfloor V\rfloor$. Thus $U<2$ and $V<0$ at a common border force one copy. Its dimension remains continuous.
4. If at most $k-1$ copies occur through $b_1$ and at least $k$ occur below $b_2$, the $k$th rank lies between them. Insert required ranks and update the residual floor. Insertion requires a lower edge above the largest possible chiral endpoint, even if the current count has been resolved. This conservative rule can postpone recovering a level.
5. `exact=true` inserts only a prefix whose total count has closed. With `exact=false`, lower counts alone can mandate ranks. In either case the new slots are assigned to the lowest remaining levels in their channel, in nondecreasing order and counting multiplicity. `exact_prefix` records count closure at insertion, not certainty about an individual dimension.
6. Optimize normalized displacements of the vacuum, levels and coupled dimensions. For close pairs the mean and second moment constrain the squared half-separation by the variance. Assign the lower and upper bounds asymmetrically only with the established rank order. Replay reconstructs this order from the initial bands and each insertion. Intersect the implications with exact rational arithmetic, then repeat.

## What is checked

HiGHS proposes functionals on a finite grid. Arb checks their sign on continuous cells with a Taylor remainder and Bernstein coefficients. A generating-function bound on the Laguerre rows controls all large energies and spins using the slow thermal term. Python interprets the stored binary floating coefficients as exact dyadic rationals before interval evaluation. A repaired thermal coefficient may also be stored as an exact rational string. The objective sign and all indices must be integers. The [search options](performance.md) change how candidate vectors are obtained. Neither the simplex statuses nor the estimated correction enters the replay.

The solver’s built-in `imb verify` reassembles the derivative polynomials with a second formula and recomputes every bound and state. It shares the physics conventions, null subtractions, spin signs, thermal terms, line labels, floors, current handling, Taylor remainder, Bernstein sign tests, infinite tail and update logic. A shared error can survive both passes. The [model controls](checks.md) test these conventions on known finite character expansions. This is a numerical verification with explicit assumptions. The [second checker](../independent/METHOD.md) independently constructs the modular rows, short characters, continuum and tail enclosures and rational state implications. It checks that the saved successor follows from the certified inequalities, then hashes that supplied file. The built-in replay reconstructs the successor and checks exact equality. Equality of output hashes alone would establish only which file was checked. Both approaches assume the same physical model and mathematical conventions.

Only an empty intersection of verified bounds gives a conditional exclusion. An LP failure, an unavailable rank, a verification failure or an exception is inconclusive. The auxiliary `branch.cause` helper requires a single previously verified batch with a matching input digest. It accepts only movements and counts. A negative first-moment upper bound need not contradict anything.

## Plan format

A plan has a `problem`, optional shared `common` options and a nonempty list of `rounds`. Per-round settings take precedence. Physical values are quoted decimals or fractions. This example illustrates the format.

```json
{
  "problem": {
    "c": "1.148", "dc": "0.001",
    "centers": ["0.066", "0.116"], "dd": "0.001", "cut": "0.117"
  },
  "rounds": [{"li": 13, "lr": 9, "jmax": 2}]
}
```

An earlier five-round search with these two broad scalar inputs reached orders (53,43) in a reduced search space and left the starting c interval unchanged. For an example that contracts c, use `examples/t2.json`.

`dc` and `dd` are half-widths. An entry `["0.12","0.001"]` overrides `dd` for that band. Every supplied scalar band must precede the residual `cut` in its sector. Bands must be ordered within a sector and have disjoint interiors. Exactly at the floor another copy is allowed.

| Family | Bulk scalar labels | Auxiliary sectors | Spin denominator |
|---|---|---|---:|
| `ordinary` (default) | 1 | none | 1 |
| `so37` | 1, 2, 3, 4 represent 1, L, M, N, corresponding to $SU(2)_7$ spins 0, 3, 1, 2 | 5 through 16 | 9 |
| `zpair` | 1 even E, −1 odd O, 3 projected twisted T | 2 half-integral X | 2 |
| `z2` (experimental) | 1 even, −1 odd with O=T by self-gauging | 2 | 2 |
| `pf5` (experimental) | 1 neutral, 2 and 3 each represent a conjugate doublet | 4 through 9 | 5 |

The line hypotheses require integral channel multiplicities, including in defect traces. The cyclic systems assume a nonanomalous symmetry. `pf5` also identifies order and disorder sectors. The `so37` plan assumes the full unitary $SO(3)_7$ category. Reflection exchanges $(a,b)$ with $(b,a)$. The recorded sector is that of positive spin, with its partner given by `parity`. For the paired gauging the parent is E+O, the partner E+T. The even trace is shared.

Provide integer `charges` for each input of a line plan. A paired plan uses separate `cuts` indexed by sector number strings. Absent sectors have no gap. The common `cut` is the largest floor. `j` in states and `keys` in plans is the spin numerator. `J` sets the largest trial spin on the LP grid. `jmax` restricts the new count objectives. Both are in physical units. Higher spins always enter the sign checks.

Use `targets` to select movements. Integer 0 means the vacuum and positive integers identify supplied slots. To follow a promoted level use `{"spin":"4","sector":3,"rank":2}`. Rank starts at one among the tracked long copies in that channel. If a fresh search has not yet established the requested rank, inspect the last verified prefix and extend the counting schedule. An empty `keys` list skips new count objectives. `delta_targets` selects direct dimension objectives among the coupled scalars being moved. `move_goal` is the sampled cost cutoff for movement proposals. See `spec.py` for the defaults.
