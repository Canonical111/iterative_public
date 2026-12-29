# PF₅ as a reconstruction control

The diagonal ℤ₅ parafermion CFT has $c=8/7$ and two light conjugate pairs at dimensions $4/35$ and $6/35$. These exact numbers serve as comparison data. The search starts from intervals.

## Charge-resolved test

Start with $1.142\le c\le1.144$. Supply a first doublet near $[0.113,0.115]$ and a second near $[0.170,0.172]$, with the corresponding ℤ₅ charges, complete below 0.50. In [the solver input](pf_resolved_input.json) they are individual intervals in $u=\Delta+(1-c)/12$. These shifted intervals slightly relax the physical windows while $c$ varies. The conjugate sectors are paired. This test uses more information than the ordinary torus.

At [round 39](resolved_metrics.csv), the enclosing charge interval is

$$
1.142857142857142795261429357\le c\le1.142857142857142919545306277 .
$$

It contains $8/7$. All 393 interval comparisons in [the final table](resolved_table.csv) contain the corresponding reference dimensions. Among them 157 are local intervals, representing 261 required local copies before expanding opposite spins. The other 236 are auxiliary intervals. This is a finite reconstruction check. It does not prove a unique theory.

The `physical` flag separates local and auxiliary rows. `copies` is the multiplicity represented by one entry. `spin` can be fractional for defects. `exact` is the rational comparison dimension. The [remaining floors](resolved_doors.csv) constrain additional states in the indicated channel.

## Lower-information controls

| Problem | Initial state | Progress | Final ranks |
|---|---|---|---|
| Ordinary torus, complete to 0.50 | [plain](pf_ordinary_input.json) | [9 rounds](plain_metrics.csv) | [5](plain_table.csv) |
| Ordinary torus, complete to 0.20 | [shorter input](pf_start_input.json) | [3 rounds](pfStart_metrics.csv) | [4](pfStart_table.csv) |

Both recorded controls leave the starting charge interval unchanged. The different run lengths preclude a matched-cost comparison. [Rational group data](pf5_spectrum.csv) and [the reference table](PF5_vir.csv) are supplied for comparison. The historical ℤ₅ implementation is separate from the stock solver. This folder contains the starting states and result tables.

Two further tests use different hypotheses. The [deliberately displaced doublets](../../records/PF5/) use a fuller spectrum and have standalone functional checks. The [two-candidate example](../../records/two-candidates/) uses a nonanomalous ℤ₂, without self-gauging.
