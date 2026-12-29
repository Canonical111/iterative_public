# Fourteen supplementary spectra

[Full endpoints](bounds.csv) · [Ordered local ranks](ordered.csv) · [Inputs](inputs.json) · [Sector ranks](levels.csv) · [Floors](residual.csv) · [Counts](counts.csv) · [Twists](finite_twists.csv)

These are fourteen local spectra from nine sets of modular equations. A parent and its gauging share one central charge and some states. The labels identify hypotheses. They do not establish that each spectrum exists or that all fourteen correspond to distinct theories. The five spectra in the [manuscript](../../paper/) are tabulated separately.

Each row gives enclosing intervals, rounded outwards. The scalar gap is the dimension of the lightest nonidentity local scalar. A rank counts one scalar or one opposite-spin pair, including multiplicity.

| Spectrum | Input | Central charge | Scalar gap | Required ranks |
|---|---|---:|---:|---:|
| C | C_ord | [1.174591, 1.174612] | [0.05816, 0.05867] | 74 |
| L | L_zpair | [1.1746939831, 1.1746939867] | [0.077482805, 0.077482829] | 118 |
| Lhat | L_zpair | [1.1746939831, 1.1746939867] | [0.0486605703, 0.0486605786] | 117 |
| G | G_ord | [1.198376, 1.198397] | [0.07363, 0.07414] | 95 |
| D | DO_zpair | [1.2021054, 1.2021078] | [0.0733535, 0.0733571] | 102 |
| O | DO_zpair | [1.2021054, 1.2021078] | [0.175506, 0.175526] | 102 |
| V | WV_zpair | [1.202096, 1.202117] | [0.081761, 0.081776] | 103 |
| W | WV_zpair | [1.202096, 1.202117] | [0.073348, 0.073361] | 105 |
| R39 | R39_z2 | [1.204468, 1.204484] | [0.0763549, 0.0763595] | 77 |
| K440 | K440_z2 | [1.204465, 1.204486] | [0.0763522, 0.0763599] | 71 |
| B372 | B372_fresh | [1.2046855, 1.2046876] | [0.0725766, 0.0725861] | 103 |
| B372hat | B372_fresh | [1.2046855, 1.2046876] | [0.077672, 0.077685] | 105 |
| P116 | P116_zpair | [1.257096, 1.257117] | [0.08700, 0.08750] | 54 |
| P116hat | P116_zpair | [1.257096, 1.257117] | [0.05859, 0.05895] | 54 |

## Hypotheses

All systems share the [unitarity, spin and parity conventions](../). The lower limits in this table apply to **additional** scalar primaries. Every listed scalar window supplies one copy. The vacuum is separate.

| Local spectra | Equations | Input windows | Lower limits |
|---|---|---:|---|
| C | Ordinary torus | 6 | 0.60 |
| G | Ordinary torus | 14 | 1.94 |
| L and Lhat | Paired | 18 | E and O at 2, T at 0.525 |
| D and O | Paired | 18 | E, O and T at 2 |
| W and V | Paired | 22 | E, O and T at 2 |
| R39 | Self-gauged | 14 | E and O at 2 |
| K440 | Self-gauged | 14 | E and O at 2 |
| B372 and B372hat | Paired | 22 | E, O and T at 2 |
| P116 and P116hat | Paired | 18 | E and O at 2, T at 0.15 |

In `inputs.json`, the initial central-charge interval is `c ± dc`. Scalar entries are center and radius pairs, or centers with a common radius `dd`. The corresponding sector labels are in `charges`. The default lower limit `cut` is replaced by the entry in `cuts` when present. These input widths encode hypotheses, with no statistical interpretation.

The paired rows list the parent first and its gauging second. E (code 1) is the even untwisted sector, O (−1) the odd untwisted sector and T (3) the projected twisted sector with integer spin. The two local spectra are E + O and E + T. The half-integer channel (2) is auxiliary. In a self-gauged system T is identified with O. The ordinary systems use a single local channel (1). The name of the gauging of D is also O.

Three odd inputs in the D and O problem came from W. The W and V calculation is separate. B372 uses the revised input `B372_fresh`. The earlier list was excluded at round 16. No further conjectured relations among these theories are imposed.

## Reading the records

- [bounds.csv](bounds.csv) gives the full charge and gap endpoints. `round` counts direct iterations. The final intervals can also incorporate verified refinements under the same assumptions. `cgain` and `lgain` compare widths with the saved starting round, `earlier` counts its local ranks and `ranks` counts the final list. `separated` tests separation within sectors. `further` and `further_twice` count new ranks and intervals at least twice as narrow as the direct result. The scalar and spin-one pair counts use a strict cutoff at dimension 2.
- [levels.csv](levels.csv) gives one row per sector rank `k` at absolute spin `j` in channel `g`. The `bulk` column lists the local spectra that contain this channel. An empty entry is auxiliary. [residual.csv](residual.csv) gives a lower bound on the dimension of any further rank in each channel.
- [ordered.csv](ordered.csv) merges local sectors at each spin. For rank k, sort the lower and upper endpoints separately. Cap the kth lower endpoint by the smallest floor for further levels. The kth upper endpoint remains valid if another level intervenes. Strict counts below 2 can tighten these bounds. The column `sectors` lists possible labels. A true `tail_possible` allows an unlisted state at or below this upper endpoint. Here `isolated` requires separation from adjacent ranks and the unresolved tail across all local sectors.
- [counts.csv](counts.csv) uses strict dimension cuts and omits the vacuum. Signed counts include both spin orientations. A blank upper entry means only a lower bound is available. [finite_twists.csv](finite_twists.csv) bounds the least twist among spinning primaries in each finite spin range. These lower bounds do not extend to arbitrarily high spin.
- [chains.csv](chains.csv) identifies direct calculations, verification records and endpoint digests. The [snapshot](../../snapshot.json) identifies the export that combines them. Run `python3 -B tools/check.py` from the repository root to check the saved data. The compact export omits full solver states, fit comparisons and individual search logs.
