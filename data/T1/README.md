# T₁ spectrum

[Local primaries](output/current/spectrum.csv) · [Twisted primaries](output/current/defect.csv) · [Spin and twist plot](figure/T1_spin_twist.pdf) · [Figure source](figure/) · [Hypotheses](../README.md)

The self-gauging condition identifies the untwisted odd and twisted even spectra. The parity pairing is imposed separately in each sector. The [coverage records](../../records/) explain the two routes to this calculation.

| Quantity | Recorded bound or count |
|---|---:|
| Central charge, both endpoints rounded | 1.1175252621683089767125983176249 |
| Nonidentity relevant scalars | 11 |
| Local ranks below 12 | 243 |
| Local ranks below 14.071 | 369 |
| Local primaries below 14.071 counting both spin signs | 682 |
| Twisted pairs below 14.006 | 167 |

The current record is stage 91. It gives 516 required local ranks and 216 twisted pairs, including intervals above the completeness thresholds. For a nonzero spin each rank represents two orientations. A rank is local for `g=1` (even) or `g=-1` (odd). The twisted table contains `g=2`, the odd twisted sector $X$ with half-integer spin.

In each sector and spin the rank orders dimensions, beginning at one. `name` is a stable identifier within the record. `delta_lo,delta_hi` and `twist_lo,twist_hi` are outward endpoints. The `shifted` columns compare the twist with $(c-1)/12$ while retaining the correlation with $c$. The [residual floors](output/current/ranks.csv), [local counts](output/current/cutoffs.csv) and [twisted counts](output/current/defect_cutoffs.csv) determine where counts are complete.

The [finite-spin bounds](output/current/local_gap.csv) place the minimum at $|J|=20$ through spin 20. Through spin 29 only 20, 24 or 26 can minimize it, and all local twists in that range exceed $(c-1)/12$. This does not determine the infinite-spin limit. Outside the complete region in the figure, empty space may simply reflect unresolved operators.

[Summary](output/current/summary.json) gives the charge endpoints and counts. [Trajectory](output/current/trajectory.csv) includes multiple continuations from common starting states. Its final row need not give the strongest bound. [The replay index](output/index.csv) identifies the checked batches. The two rows `original` and `bands` refer to 82 previously available inequalities checked again. The remaining rows cover 3,879 inequalities of this refinement. These receipts do not amount to a fresh replay of all earlier rounds by two separate programs.
