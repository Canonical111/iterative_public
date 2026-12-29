# Provenance and scope

The solver was extracted from the iterative modular bootstrap work in the Virasoro research project. The package converts the working scripts to relative Python imports, adds input validation, a CLI and regression tests, and separates search from arithmetic replay. Earlier output directories, machine-specific dispatch scripts and private correspondence are omitted.

The input spectra and proposed sector assignments for T₂, T₃, T₄ and its gauging are from Dalimil Mazáč and Zechuan Zheng, [*New irrational 2d CFTs from boundary bootstrap*, arXiv:2612.41365](https://arxiv.org/abs/2612.41365), and the [accompanying archive](https://github.com/Canonical111/boundary/tree/6cc8ec72a4f6835dd7f71623983b9c11f4e42453/data). The fitted centers were used to form input intervals or as comparison points. The [archive's MIT notice](boundary-LICENSE.txt) accompanies those data. The solver and checker are distributed under their own [MIT License](../LICENSE).

The example scripts assume no connection to other repositories. The ordinary reference runs use the T₂, T₃, T₄ and T₅ labels C148, X, T and its proposed gauging. The respective experiment IDs in the tables are T2derive through T5derive. Xshort is the five-scalar line test. XlineA supplies 13 scalar bands and ZlineA is the paired test.

The package includes the iterative count and displacement engine, moment updates, the arithmetic checker and optional line kernels. Experimental self-dual kernels have no complete reference runs here. The tables include limited comparisons from branch and alternative-fit studies. Branch enumeration, partial holdouts and cluster profiling remain separate research workflows. No T₁ data or new claims about T₁ are included.
