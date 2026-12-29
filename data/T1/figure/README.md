# T₁ local and twisted spectra through spin 20

[The vector PDF](T1_spin_twist.pdf) shows the charge-resolved nonvacuum Virasoro primary ranks in the checked local and twisted tables at absolute spins from 0 to 20 whose twist intervals intersect $0\leq\tau\leq10$. An upward arrow at the top edge marks an interval extending past 10. Its true lower endpoint is retained. The diagnostic log gives the number inside, across and above this display range. A nonzero spin stands for both orientations. Blue circles denote the even sector of the internal $\mathbb Z_2$ and purple diamonds the odd sector. Green triangles show half-integer spins in the odd twisted sector $X$. Those are defect states. Only the circles and diamonds represent local operators of the bosonic CFT. The [project overview](../README.md) states the hypotheses, including self-gauging, and the dimension range for which the counts are exact.

The ordinate is $\tau=\Delta-|J|$. Markers sit at interval midpoints when the midpoint fits inside the panel. Vertical bars give the bounding endpoints when the interval is visible at this scale. Overlapping markers can represent more than one required rank. The bounds carry no probability interpretation. The two charges are displaced slightly to the left and right of each integer in the main panel to keep both visible. The inset plots the same data at the exact integer and half-integer positions and enlarges $0\leq\tau\leq0.12$. Neither panel connects distinct spins. Sparse coverage at high spin reflects the number of ranks bounded to date. White space alone does not exclude a primary.

The title gives $c \simeq 1.1175252621683089767125983176249$ to 31 decimal places under the stated assumptions. The endpoints $c_{\min}$ and $c_{\max}$ both round to this value. Their separation satisfies $c_{\max}-c_{\min}<8.0592\times 10^{-33}$. The plotting code computes this strict upper bound from the outward endpoints and the saved interval width. The thick red dashed line marks $(c-1)/12$. Both endpoints of the threshold interval round to $0.009793771847$ at the displayed precision. The finite set of spins alone cannot establish a limiting trajectory or a global twist gap.

Of the 557 intervals reaching the plotted range, 189 are even, 194 are odd and 174 are in $X$. The inset contains 64 intervals. The main panel contains 556 intervals entirely within the frame. A further 82 intervals at these spins lie wholly above it. The data tables include all 446 local and 193 twisted ranks bounded at these spins. The report records independent MPFR checks of 3879 inequalities in this refinement.

## Sources and checks

The plot reads the outward-rounded `twist_lo` and `twist_hi` columns of [spectrum.csv](../output/current/spectrum.csv) and [defect.csv](../output/current/defect.csv). It checks each spin and charge against [spin.csv](../output/current/spin.csv) and [defect_spin.csv](../output/current/defect_spin.csv), two separate summaries of the same calculation. [summary.json](../output/current/summary.json) supplies the charge and threshold. The plotting script confirms the displayed digits from both endpoints using exact decimal arithmetic. Plot generation fails if the independent MPFR check count differs from the number of new inequalities, if any rank is duplicated, if an interval straddles the top of the inset, or if the inset hides data.

Use `sha256sum -c manifest.sha256` from this folder to verify the supplied files against the inputs. Vector paths may differ between Wolfram versions. The PDF digest describes this export.

## Reproduction

Use a Wolfram Engine with `wolframscript`, MaTeX 1.7.10, a working LaTeX and Ghostscript configuration, and the `txfonts` and `color` LaTeX packages. MaTeX may be installed normally or supplied as `vendor/MaTeX` next to the script.

In a scheduled allocation, from the figure folder, run

```sh
wolframscript -file "$PWD/run_plot.wls" "$PWD/T1_spin_twist.wl"
```

The reusable plot file returns a graphic and diagnostic counts. The batch wrapper closes Wolfram kernels and propagates failures. The script exports `T1_spin_twist.pdf` and a 200 dpi preview called `T1_spin_twist.png`. The preview is only needed for visual inspection.

To reproduce the serial Slurm run in an empty scratch directory, set `work` to that directory and use the following commands from the figure folder. The batch script expects the four tables and the summary beside the source. A local MaTeX installation must already be available on the compute node.

```sh
cp T1_spin_twist.wl run_plot.wls plot.sbatch "$work/"
cp ../output/current/{spectrum.csv,spin.csv,defect.csv,defect_spin.csv,summary.json} "$work/"
cd "$work"
id=$(sbatch --time=0 --parsable plot.sbatch)
scontrol show job "$id" | grep 'TimeLimit=UNLIMITED'
```

The batch job hashes the source and data before and after rendering. It requests one CPU, 4850 MiB of memory and no wall-time limit. Its diagnostics appear in `run.log` and `slurm-<jobid>.out`.
