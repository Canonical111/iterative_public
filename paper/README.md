# Paper tables and Figure 1

The `v1` directory denotes the manuscript snapshot used for submission preparation. Its revision is in [snapshot.json](../snapshot.json). The later spectrum files are kept separate. No public version number or posting date is inferred from this directory name.

| Item | Inputs | Product |
|---|---|---|
| Table 1 | [Unrounded enclosures](v1/endpoints.csv) | [CSV](generated/table1.csv) and [LaTeX](generated/table1.tex) |
| Table 2 | [Selected alternatives](v1/assumptions.csv) and [exact windows](../data/input_windows.csv) | [LaTeX](generated/table2.tex) |
| Table 3 | [Signed couplings](../higher-genus/outputs/compared_signs.csv) | [CSV](generated/table3.csv) and [LaTeX](generated/table3.tex) |
| Figure 1 | [Local and twisted spectra](../data/T1/output/current/) | [PDF](../data/T1/figure/T1_spin_twist.pdf) and [reproduction instructions](../data/T1/figure/) |
| Updated bounds | [Latest endpoints](../data/summary.csv) | [CSV](generated/latest.csv) and [LaTeX](generated/latest.tex) |

From the repository root, `python3 -B tools/tables.py` compares all generated products. Use `--write` to regenerate them or `--out DIRECTORY` to keep a separate copy. The script reads the paper's displayed precisions, checks both ends against the recorded enclosures and requires the rounded results to agree with [the printed numbers](v1/printed.csv) and [signed entries](v1/printed_ope.tex). Table 2 is a transcription of the chosen inputs. Its generation checks formatting and leaves the physical validation of the assumptions to the branch records.

Use the rows within a four-column table with `amsmath`, `amssymb` and `multirow`. Use the same interpretation of † and * as in the draft. † marks an unchanged scalar input on T₂. * indicates that the widest T₁ range uses additional unitarity and mixed sphere tests near $c=1$.

For Table 1 the midpoint is rounded to the displayed precision and the radius is the smallest integer, in units of the last place, that encloses both endpoints. Table 3 rounds lower endpoints downward, upper endpoints upward and fits to nearest. The signs use $C_{112},C_{116}>0$.

The T₁ plot is based on stage 91. The OPE analysis uses its own earlier round-70 input. The printed T₃ and paired bounds use the symmetry-resolved calculations at rounds 37 and 38. The latest data also incorporate exchanges with the corresponding ordinary torus constraints.
