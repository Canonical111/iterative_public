# Unitarity at spin one

This step uses the existence of a unitary local CFT, beyond nonnegativity of the spectrum in the torus equations. Suppose a local primary had $(h,\bar h)=(1,0)$. Take a nonzero Hermitian combination $j$ and normalize its two-point function to $1/z^2$. Its simple pole with itself vanishes by antisymmetry. It generates an abelian current algebra. The stress tensor $T_j=\frac12:jj:$ has central charge one. Its action on $j$ is the same as that of $T$. Thus $T'=T-T_j$ commutes with $j$ and $T_j$, and generates a unitary Virasoro vacuum representation of central charge $t=c-1$. This is the abelian case of the [coset construction in Ginsparg, Sec. 9.5](https://arxiv.org/pdf/hep-th/9108028#page=77).

The exclusion can be checked directly without a classification. Write $L_n$ for the modes of $T'$, with $L_n^\dagger=L_{-n}$. Consider the level-six vector

$$
|\chi\rangle =
\left(-108 L_{-6} -264 L_{-4} L_{-2}+93 L_{-3}^2+64 L_{-2}^3\right)|0\rangle.
$$


The [commutator check](src/current.py) moves the leftmost generator through each vacuum expectation value using

$$
[L_m,L_n]=(m-n)L_{m+n}+\frac{t}{12}(m^3-m)\delta_{m+n,0}.
$$

It builds each entry as a polynomial over the rationals, using $L_n|0\rangle=0$ for $n\ge -1$. The [record of the calculation](current_check.json) gives

$$
\langle\chi|\chi\rangle=t(t-\tfrac12)(166632+3072t)<0\qquad(0<t<\tfrac12).
$$

An exact local current is therefore impossible, including in either charge sector. The argument applies to $(0,1)$ by exchange of the chiralities. At $t=0$ the norm vanishes, which is why this exclusion is inapplicable to the endpoint itself. A long pair with $\Delta$ arbitrarily close to 1 still participates in the modular test. No positive twist gap has been added.
