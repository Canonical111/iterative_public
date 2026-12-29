# What the T₂–T₅ tests establish

The candidate centers were fitted using torus information. Comparing to those fits checks consistency. Agreement alone is weak evidence for an isolated CFT, especially for broad overlapping ranges. Every result below assumes the hypotheses in [the method](method.md). All charge intervals here are rounded outward. Widths are approximate.

## Ordinary torus

The four ordinary plans assume one copy in each listed scalar interval of half-width 0.00001, with no other scalar below 2. They supply no spinning levels. Each runs 12 rounds through orders (37,27) at the two modular fixed points.

| Plan | Initial c | Input scalars | Final width of c | New ranks | Separated new ranks | Fitted centers inside |
|---|---|---:|---:|---:|---:|---:|
| T₂ | [1.147, 1.149] | 13 | 6.64 × 10⁻⁵ | 83 | 18 | 59 / 59 |
| T₃ | [1.161, 1.163] | 13 | 9.21 × 10⁻⁵ | 85 | 13 | 64 / 64 |
| T₄ | [1.170, 1.172] | 13 | 9.47 × 10⁻⁵ | 85 | 9 | 69 / 69 |
| T₅ | [1.170, 1.172] | 15 | 1.07 × 10⁻⁴ | 86 | 11 | 43 / 43 |

A new rank is mandatory under the stated assumptions. A separated rank is isolated from adjacent intervals and any untracked level in its own channel. The comparison denominator counts only new ranks with fitted counterparts. The fits are approximate and their last digits need not be reliable.

A separate ordinary calculation (`common10`) started from all the same scalar windows and $1.10\le c\le1.20$. It initially allowed extra scalars down to 0.100. It bounded c inside each rounded window and excluded additional relevant scalars. The [links to later inputs](../results/inferences.csv) record the initial residual floor as `hypothesis`, the narrower charge test as `anchor`, its unlisted scalar floor as `unlisted_min` and the follow-up as `target`. This calculation does not derive the input centers or line labels. Its branching code and proofs are outside the seven plans.

### T₂ sensitivity

The round-12 charge interval is [1.1480830992, 1.1481494631]. From the same round-11 box, testing both signs with `move_goal=1` instead of 0.998 gave a width of 6.6326 × 10⁻⁵ at (37,27) and 6.6043 × 10⁻⁵ at (73,59). These are charge-only searches. Increasing the order had little effect on that box.

The [four-round continuations](../results/t2_continuations.csv) start from the same round-12 output. The first two rounds retained ordinary count and moment objectives. The last two focused on displacement bounds through (49,39). The final width was 6.59 × 10⁻⁵ with unchanged inputs, 3.01 × 10⁻⁵ after narrowing just the first scalar to ±10⁻⁶, and 1.11 × 10⁻⁶ after narrowing all thirteen to ±10⁻⁷. The last two change the hypotheses. These comparisons diagnose T₂ only.

## T₃ with proposed lines

Both line plans use $c\in[1.161,1.163]$, scalar half-width 0.00001 and the proposed unitary $SO(3)_7$ line system.

* `t3-five-lines` (`Xshort`) specifies five labeled scalars and no other scalar below 0.30. In ten rounds through (27,21) it requires exactly thirteen scalar copies below 2, eight beyond the input list. It separates all 16 new physical ranks and gives a charge width of 5.35 × 10⁻⁶.
* `t3-lines` (`XlineA`) explicitly specifies exactly thirteen labeled scalar copies below 2. Sixteen rounds give $c\in[1.162077917325749,1.162077917332865]$. The last six rounds refine c and the input dimensions using existing higher slots. Of 40 additional bulk ranks, 36 are separated. All 39 available fitted comparisons agree. The `em6s` fit itself assumes the lines.

The exact decimal 1.16207792 is outside the latter interval, although every value in the interval rounds to it. The original centers of input slots 1, 4, 7, 9 and 11 are slightly outside their refined intervals. For example, the first input moves to [0.07807743652660572, 0.07807743652843829] compared to the fitted 0.07807743653352262. These shifts fit within the specified half-widths.

## T₄ and T₅ under the proposed gauging

`t45-pair` (`ZlineA`) starts from common $c\in[1.170,1.172]$ and assumes a nonanomalous $\mathbb Z_2$ gauging. Exactly eight shared even E, five parent odd O and seven projected twisted T scalar slots lie below 2, each within 0.00001 of the supplied center. The two physical traces are E+O and E+T. The auxiliary X trace has no imposed gap.

Thirteen rounds through (37,29) give [1.17135431842, 1.17135470529]. Rounds 11–13 targeted the first three projected twisted spin-4 ranks after inspection of earlier rounds. The final orders describe the last objectives, which need not cover every spin.

| Comparison | New ranks | Separated | Fitted centers inside |
|---|---:|---:|---:|
| Parent T₄, `xp150` | 58 | 54 | 55 / 55 |
| Gauged T₅, `xpo91` | 57 | 52 | 21 / 39 |

Eight of the eighteen T₅ discrepancies occur in the shared even sector. All eight T₄ estimates lie inside the same intervals. The other ten are projected twisted levels. The earlier `sj4v` estimates agree in 16 of the 18 cases. The pattern points to sensitivity to the chosen fit or assignment. See [each discrepancy](../results/partner_misses.csv).

The two remaining discrepancies are both projected twisted spin-4 levels. In particular, the second lies in [4.74450284754, 4.74455980176]. Neither the working value 4.74397511 nor the earlier 4.74482749 is compatible. The other spin-4 intervals and the residual floor also exclude those exact decimals at that spin. The [spin-4 comparison](../results/spin4.csv) includes the separate T₄-only (`PlineA`) and T₅-only (`QlineA`) inputs, both at round 13. Those two auxiliary runs are outside the bundled plans. Excluding fitted numbers under these hypotheses does not exclude the putative theory.

## Tables

[Summary](../results/summary.csv) records the last orders, stage, charge envelope and physical counts. `clean_to` is a dimension threshold below which all ranks have been counted, with `complete` giving their number. `scalar_extra` bounds any untracked scalar from below. [Levels](../results/levels.csv) gives the individual physical intervals. `added=0` marks an input. A positive value gives the insertion round. Rank counts within absolute spin and sector. The two partner lists repeat E, so adding the two totals would double count E. `ref_run` identifies the fitted comparison. `inside` compares the chosen decimal. `prior_inside` records agreement with an earlier or alternative archived estimate. A blank `previous` means no earlier estimate was available. Some rows encode this with `prior_inside=False`. Interpret that flag only when the corresponding numeric estimate is present.

The [verification notes](checks.md) describe how to read the [replay receipts](../results/replay.csv) and how to reproduce or import the longer runs. The 610 table rows include shared levels once per physical trace. The two T₃ line runs also have different input lists, so those rows do not form a single spectrum.
