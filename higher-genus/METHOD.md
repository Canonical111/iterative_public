# Conditional bounds on T₁ bulk three-point coefficients

## What is inferred

In the two-dimensional Virasoro theory called T₁ or C117 in [Mazáč and Zheng](https://arxiv.org/abs/2612.41365), take two-point functions of primaries to have unit normalization. We ask which three-point data are necessary given a proposed bulk spectrum. We use only crossing of bulk four-point functions on the sphere and of the partition function on a particular genus-two surface. All archived couplings are held out of these inequalities.

An interval is a necessary condition on every solution with the specified input. A positive lower bound on a square forces a coupling. A small upper bound alone allows a zero. Agreement with an interval is a check on a fit, with a strength that depends on the width of the interval. The calculation gives no converse existence result.

## Spectrum that enters the proof

The input state `inputs/ordinary70.json` is the output of the separate torus calculation at round 70. Its central charge interval is

$$
1.117525262168308976711819314 \le c \le 1.117525262168308976713422092 .
$$

The upstream assumptions include compactness, unitarity, a unique vacuum, a bosonic spectrum with integer spins, equal left and right central charges and an internal nonanomalous $\mathbb Z_2$. Opposite spins have equal multiplicity and charge. Gauging the involution preserves the torus spectrum. The original windows are $c\in[1.117,1.119]$, $\Delta_1\in[0.088,0.090]$ and $\Delta_2\in[0.129,0.131]$. One input route takes these as the first two primaries with charges $-1,+1$, allowing additional primaries starting at $0.129$. The alternative takes a gap to $0.20$ beyond the pair and leaves both signs unspecified. The exclusion of the other cases and the derivation of the final spectral intervals belong to the upstream calculation. Here the **entire round-70 state** is a hypothesis. Replaying this package alone does not rederive it from three windows.

The torus coordinate is $u=\Delta+(1-c)/12$. If the vacuum coordinate is $u_0$, then $c=1-12u_0$, $\Delta=u-u_0$ and the sphere thermal energy is $E=u-1/12$. Working with the last expression preserves the input correlation. `src/util.py` checks the exact source digest, the correspondence with `inputs/ranks.csv` and the primary multiplicity of every row. Use zero-based row order after the CSV header for the index $k$. Row 0 represents the vacuum and its two endpoints store $c$. The column `slot` can be empty for later rows. The code uses the original rational endpoints from the JSON.

There are 353 listed nonvacuum primary orbits and 243 lie below dimension 12, including 49 scalars. A nonzero spin orbit represents a pair at $+J,-J$. The spin and charge floors for unlisted primaries are part of the input. All are at least 12.218. The eleven nonidentity scalars with $\Delta<2$ have indices $1,\ldots,8,10,11,12$. Index 9 has spin one. Every external scalar is isolated, with multiplicity one. We infer no extra OPE selection from the proposed Ising duality, and we make no identification of opposite-spin couplings by spatial reflection.

The earlier OPE bounds in `reference/earlier_four.csv` use a different hypothesis, with 245 primary bands, a reflection assumption and the proposed Ising duality. Under the present torus assumptions the former slot 191 misses all charge-even scalars, and there are 29 even nonvacuum scalars below 12, versus 28 in the older hypothesis. We never intersect the two sets of bounds. The charge labels here refer to the ordinary internal involution. They are independent of the sign of the spin.

## Sphere crossing in pillow coordinates

We follow [Maldacena, Simmons-Duffin and Zhiboedov](https://arxiv.org/abs/1509.03612) and [Beşken](https://arxiv.org/abs/2106.08999) for the pillow representation. The paired norms, sign convention and final Cauchy–Schwarz test also draw on the separate T₁ analysis in `t1_exact/notes/pillow.part` and `t1_exact/notes/mixed.part`. The treatment of both modular fixed points and the continuous remainder here uses the interval spectrum above.

For a plane cross-ratio $z=\theta_2(\tau)^4/\theta_3(\tau)^4$ write $\tau=x+iy$ and $q=e^{\pi i\tau}$. Divide out the external coordinate factors to work on the pillow. For a scalar of dimension $\delta_a$, set $p_a=4\delta_a-c/4$. For a four-point function with two $a$ and two $b$ the weight is $p=(p_a+p_b)/2$. More generally $p$ is the sum of the four external dimensions minus $c/4$. Write $S\tau=-1/\tau$, $T\tau=\tau+1$ and $L_p(\tau)=|\tau|^{-2p}$. We keep the vacuum shift in the exponent.

For a primary of weights $(h,\bar h)$ and descendant levels $(n,m)$ the basic factor at an insertion is

$$
16^\Delta e^{-\pi y(\Delta+n+m-c/12)}
 e^{i\pi x(h-\bar h+n-m)} b_n(h)b_m(\bar h).
$$

One common positive factor is suppressed. The numbers $b_n$ depend on the external ordering. They are coefficients of the chiral elliptic recursion function $H$ multiplied by $\prod_{\ell\ge1}(1-q^{2\ell})^{-1/2}$. It is the full pillow series that has the norm interpretation. `src/blocks.py` and `src/pairs.py` implement the recursion using every ordered Kac rectangle at replay. The search can pair conjugate rectangles. The power in $q$ and the shift of the internal weight are both $mn$ for a rectangle with sides $m,n$, including when only even powers are stored. The code treats the vacuum without a level-one state. Ward identities check the normalization through level two.

Use radial order $(\infty,1,z,0)$ and denote the identical four-point functions by $F_a,F_b$. Let $G,H_{ab},D_{ab}$ denote the pillow amplitudes in orderings $abba,aabb,abab$. In this paragraph $H_{ab}$ is the entire mixed amplitude, distinct from the chiral recursion function. Their crossing equations include

$$
\begin{aligned}
F_a(\tau)&=L_{p_a}(\tau) F_a(S\tau),\\
G(\tau)&=L_p(\tau) H_{ab}(S\tau),\\
H_{ab}(\tau)&=L_p(\tau) G(S\tau),\\
D_{ab}(\tau)&=L_p(\tau)D_{ab}(S\tau),\qquad D_{ab}(\tau)=G(T\tau).
\end{aligned}
$$

The other identical equation uses $b$. The $aa$ and $bb$ pair states have only even total spin, including their contributing descendants. Thus $T$ leaves the identical amplitudes and $H_{ab}$ invariant. In $G$, one unit of real translation supplies $(-1)^J$ where $J$ is the **total** spin including descendants. The distinct-pair chiral series has stride one. The paired equal-leg series has stride two.

Average each crossing identity with its image under exchange of holomorphic and antiholomorphic variables, and take real products in pair space. An orbit of multiplicity $m_J=1$ at zero spin or $2$ at nonzero spin has variables

$$
\begin{aligned}
X_k&=\operatorname{mean}|C_{aa k}|^2, &Y_k&=\operatorname{mean}|C_{bb k}|^2,\\
U_k&=\operatorname{mean}\operatorname{Re}(C_{aa k}C^*_{bb k}),&
W_k&=\operatorname{mean}|C_{ab k}|^2,\\
\begin{pmatrix}X_k& U_k\\U_k&Y_k\end{pmatrix}&\succeq0,&W_k&\ge0 .
\end{aligned}
$$

A mean is over orientations. A summed pair coefficient is twice the reported mean. The matrix has charge $+1$ and even primary spin. $W$ has charge $g_a g_b$ and permits odd spin. The vacuum has $X=Y=U=1$ and $W=0$. Exchanging nondegenerate scalars identifies $W_a=X_b$ and $W_b=Y_a$ when the coupling is allowed. The dual variables multiply columns normalized by $m_J16^{\Delta_k}$. The representative in a tied column has a single normalization, so the contribution of the tied row is multiplied by the ratio of these normalizations.

### Derivatives and additional evaluations

At $\tau_0=i$ or $\rho=\tfrac12+i\tfrac{\sqrt3}{2}$, let $w=(\tau-\tau_0)/(\tau-\bar\tau_0)$. In the frame with chiral factor $(1-w)^{-p}$ the expansion of each thermal exponential gives generalized Laguerre polynomials by their generating function. Set $\beta=\pi\operatorname{Im}\tau_0$, let $E$ include the levels, and let $J$ be the signed total spin. The $(r,s)$ term is proportional to

$$
 e^{-\beta E} e^{i\pi \operatorname{Re}(\tau_0)J}
 L_r^{p-1}(\beta(E+J))L_s^{p-1}(\beta(E-J)).
$$

At $i$, $S$ acts by $w\mapsto-w$. Use odd total order for an invariant channel and impose $G_{rs}=(-1)^{r+s}(H_{ab})_{rs}$. At $\rho$, $TS$ rotates the local coordinate by $\rho^{-2}$. For an invariant channel use $r-s$ nonzero modulo three. For the mixed system impose $G_{rs}=\rho^{-2(r-s)}(H_{ab})_{rs}$. The mean at opposite spins yields the symmetric Laguerre combination for even $J$, and the antisymmetric combination times $i$ for odd $J$ at $\rho$. `src/mixbasis.py` gives the real and imaginary rows. The ordering of the kernels is $X,Y,U,W_{\rm even},W_{\rm odd}$. Additional evaluations use $\tau=i\beta/\pi$ and its image with thermal exponent $\pi^2/\beta$. The derivatives, exponents and exact decimal weights of each witness are in its input packet.


## From an approximate functional to a bound

### Known families and the continuous remainder

Each packet chooses a cutoff $D_0$ of 12.218 or 16.25 in **total scaling dimension**. For each listed primary with a lower endpoint below $D_0$, retain all descendant levels whose contribution could lie below the cutoff. If $s$ is the chiral stride and $\Delta_-$ the primary lower endpoint, keep all terms with $s(n+m)\le D_0-\Delta_-$. The first omitted term is above $D_0$ even if the primary sits at the bottom of its interval. The omitted terms of every retained family must still enter the positivity argument.

Write $f_{K,g}$ for the torus lower bound on the dimension of an unlisted primary of absolute spin $K$ and charge $g$. To reach absolute spin $J$ from spin $K$ costs at least $|J-K|$ levels. At a fixed spin the unknown states have

$$
 E\ \ge\ \min\left(\max(D_0,J),\ \min_K [f_{K,g}+|J-K|]\right)-c_{\max}/12 .
$$

Only even $K$ enter the identical-pair matrix. Both parities are included for the mixed norm. The implementation checks $K=0,\ldots,35$ when $J<D_0$. Higher parent spins cost at least their spin, which exceeds the cutoff. For $J\ge D_0$, unitarity alone suffices. These bounds also apply to descendants of omitted primaries. No twist accumulation model, heavy degeneracy or guess about large-spin OPEs is used.

Apply a linear combination of crossing equations to these contributions. The unknown matrix at any omitted energy and total spin is positive semidefinite by the Hilbert-space norm interpretation. Its diagonal entries include squared overlaps of the two pair states, and its off-diagonal entry is the real overlap. The unknown mixed norm is nonnegative. The verifier works with both diagonal coefficients and a signed interval for the coefficient of the overlap. If a functional produces coefficients $x,y,u$, the tested matrix is

$$
 B=\begin{pmatrix}x&u/2\\u/2&y\end{pmatrix}.
$$

The factor of two matters because the functional contributes $xX+yY+uU$. A lower bound on $\lambda_{\min}(B)$ yields the same lower bound times the trace of the positive matrix. It is valid even for negative lower bounds. The row stored for each known orbit has four values, lower endpoints for $x,y,u,-u$. The vacuum has fixed entries and is kept as a constant.

### Proposals

The first searches use a singular-value basis, tangent inequalities and repeated linear programs with a retained simplex basis. The other searches use a primal-dual second-order cone method with Nesterov–Todd scaling in `src/cones.py` and `src/polish.py`. The condition $x+y\ge\sqrt{(x-y)^2+u^2}$ represents the two by two semidefinite constraint. A bounded scalar amplitude pair can instead lie in a rectangle. The search bounds a homogeneous quadratic on each edge. Nonnegativity on a segment is equivalent to copositivity of a two by two matrix after expressing a point as a convex combination of the endpoints and homogenizing. Such a matrix is a sum of a positive semidefinite matrix and a matrix with nonnegative off-diagonal entries and zero diagonal. When the origin is allowed, its value is also tested.

Searches use finite meshes, numerical regularization and double precision. They can miss a bound or produce infeasible proposals. A timeout or a numerical failure supplies no evidence for either side. The proof input consists of the resulting decimal weights interpreted exactly as rationals, the linear combinations to test and the proposed outward bounds. The verifier reconstructs the inequalities independently. It needs no saved optimizer matrices, primal feasible point, termination verdict or interpolation grid.

### Enclosing all energies

Let $\eta$ be the smallest positive inverse temperature used in a packet. Multiply the omitted-state kernel by $e^{\eta E}$. This leaves a positive measure with a common weight $e^{-\eta E}$. The row for the entire remainder is one lower bound on the rescaled kernel in every omitted direction. All combinations of rows in a given packet use the same $\eta$.

For a chiral derivative use the generating function

$$
 \sum_{n\ge0}L_n^{p-1}(x)w^n=(1-w)^{-p}\exp[-xw/(1-w)] .
$$

On $|w|=r<1$ the real part of $(1+w)/(1-w)$ lies between $\kappa=(1-r)/(1+r)$ and $1/\kappa$. Since $|J|\le E+c/12$, the sum of the negative parts of $E+J$ and $E-J$ is at most $2c_{\max}/12$. Cauchy's estimate bounds the absolute value of the unscaled two-sided kernel of orders $n,m$ by

$$
 r^{-(n+m)}(1-r)^{-2p}
 \exp\!\left[-\beta\kappa E+
 \frac{\beta c_{\max}}{12}(\kappa^{-1}-\kappa)\right].
$$

The code tries a finite set of radii, retaining the best verified bound. For the rescaled high-energy tail use $\beta\kappa>\eta$. Every other thermal exponential decays after rescaling. The first thermal coefficient is a constant. Enclosing the decaying terms in absolute value bounds the complete half-line above a computable $R$. The sphere proof checks the two eigenvalue directions and the mixed norm separately.

For energies below $R$ only integer $|J|\le R$ are possible. Partition each allowed energy interval into cells and write $E=l+(h-l)t$, $0\le t\le1$. Enclose exponentials by Taylor polynomials with explicit Lagrange remainders or by an interval containing both endpoints of a monotone exponential. For the uncertainty in $p$, use its midpoint $p_0$ and the Laguerre connection matrix $\exp[(p-p_0)H]$ with $H_{nk}=1/(n-k)$ for $n>k$, zero otherwise. In the generating function the order-$d$ Taylor remainder of this dependence is bounded by the preceding Cauchy estimate at $p_0$ times

$$
 e^z z^{d+1}/(d+1)!,\qquad z=-2|p-p_0|_{\max}\log(1-r).
$$

Convert each resulting polynomial to the Bernstein basis. These basis polynomials are nonnegative on the entire cell and sum to one. The least scalar coefficient, or the least eigenvalue of the coefficient matrices formed at a common degree, supplies a lower bound. The proof may subdivide a cell, keeping every resulting subcell. The stopping tolerance controls work only. The last rigorously enclosed value is used whether or not the desired sign was attained.

Known families use their actual intervals in $u$, $\Delta$ and $c$. For wide boxes the code can subdivide the primary dimension before taking the matrix bound. In packets marked `correlated`, the arguments of every retained descendant are the same thermal variable plus an integer level. The verifier checks this identity, sums the matrix polynomials on this shared coordinate and then takes the Bernstein lower bound. This avoids treating changes in the three entries as independent changes in the primary dimension. A valid matrix lower bound $B\succeq\lambda I$ may replace that complete column by $\lambda I$ on a nontarget orbital pair.

### Rational check and reuse

The reconstructed linear form is bounded from below by a rational linear inequality with a scalar constant, the known columns and one tail coefficient. For a signed lower bound both signs of each overlap are covered. Thus the lower form must be nonpositive at any solution of crossing. A packet can add a nonnegative rational multiple of a separately checked functional that is strictly positive on the unbounded directions. Apply the same check after subtracting $s t$ in the target column, where $s=+1$ for an upper bound, $s=-1$ for a lower bound and $t>0$. For every remaining unbounded matrix the exact test is

$$
 x\ge0,\qquad y\ge0,\qquad 4xy\ge\max\{|u_{\min}|^2,|u_{\max}|^2\}.
$$

The scalar and tail coefficients must be nonnegative. If $V$ is the remaining constant, including a lower bound for the bounded directions, then the observable $P_k$ satisfies

$$
 s t\,m_J 16^{\Delta_k} P_k \le -V .
$$

The recomputed endpoint is rounded outwards and checked against the saved claim. A group bound uses several target columns at the same spin with an outward bound on the ratio of column normalizations. This is important when two individual lower bounds vanish, yet their sum cannot.

For previously bounded low scalar amplitudes the exact verifier minimizes each quadratic on its allowed rectangles. It checks corners, stationary points of each edge, and the origin if present. A singular form with an extremum along a ray also has an extremum on the boundary. Both relative signs are included unless a prior inequality determines the sign. The same method allows a bounded mixed square to be treated as an interval. All other directions retain full positivity.

On a nondegenerate scalar, $U_{ij,k}^2=X_{i,k}X_{j,k}$ and $U_{i\ell,k}U_{j\ell,k}=U_{ij,k}X_{\ell,k}$, where $X_{i,k}=|C_{iik}|^2$. Divisions are made only when the denominator interval excludes zero. These are scalar rank-one identities. A spinning orbit keeps the weaker matrix condition. Sweeps through the checked inequalities retain known positive contributions, update interval intersections and propagate the sum bounds. The code carries out up to ten sweeps in the first stage and eight after including all fields. Early stopping on unchanged intervals is permitted. Each single update is valid on its own, so convergence is unnecessary for validity.


## A second constraint from genus two

The construction follows [Cho, Collier and Yin, equations (1.6), (2.23)–(2.25) and section 3](https://arxiv.org/abs/1705.05865). Take the cyclic triple cover of the sphere branched over four points. The twist fields permute the three sheets. No internal $\mathbb Z_3$ of T₁ is required. The real slice tests one modulus and does not impose all genus-two sewing relations. Keep the unique vacuum of the compact theory.

For an ordered triple of primaries set $D=\Delta_i+\Delta_j+\Delta_k$ and $X=D+n+\bar n$, with $n,\bar n$ the two chiral levels. Divide out the common positive vacuum normalization. At $y=1$ the coefficient of the primary is $(16e^{-\pi}/27)^D |C_{ijk}|^2$. Include the number of distinct permutations, namely 1, 3 or 6. For a triple with one spinning field, the two orientations contribute equally to the kernel and the coefficient is twice the mean square. For $0ii$ there are also two orientation choices when $i$ has spin. The identity couples only to the normalized conjugate pair. In particular $C_{0ii}^2=1$ in the orthonormal basis used here.

Let $a_n$ be the ratio of the chiral coefficient at level $n$ to the primary coefficient, with $a_0=1$. The full first derivative takes the form

$$
0=\sum_{i,j,k}\left(\frac{16e^{-\pi}}{27}\right)^D |C_{ijk}|^2
\sum_{n,\bar n\ge0}a_n\bar a_{\bar n}e^{-\pi(n+\bar n)}
\left(X-D_*\right),\qquad
D_*=\frac{(9\pi+5)c}{36\pi}.
$$

The sum here already ranges over all ordered triples and orientations. Do not multiply by the permutation count a second time. At the T₁ input $D_*\simeq0.32878678$. The only negative terms are the primary terms of $000$, $011$, $022$ and $112$ and their permutations. The charge of field 1 forbids $111$. All descendants have positive weight if their coupling is nonzero. The magnitude $B$ of the negative part is therefore

$$
 B=D_*+3\sum_{r=1,2}(D_*-2\Delta_r) a^{2\Delta_r}
 +3(D_*-2\Delta_1-\Delta_2)a^{2\Delta_1+\Delta_2}|C_{112}|^2,
 \qquad a=\frac{16e^{-\pi}}{27}.
$$

This explicitly retains the compact vacuum. The derivative gives an upper bound for any positive contribution once lower bounds for the other retained contributions are subtracted from $B_{\max}$. The fraction quoted in the results is a rigorous lower bound on the retained positive sum divided by $B$. Its upper estimate can exceed one because the individual input intervals need not be simultaneously saturated. The unused fraction includes unknown primaries and omitted descendants. It is neither a crossing residual nor an uncertainty in $c$.

### Reproducing the first inequality by inspection

Read the columns `primary_lo` and `primary_hi` in `outputs/feedback/renyi_terms.csv`. These are the weights **before** multiplying by the OPE square. The table gives their approximate values for the first five terms needed in the inequality. The permutations have already been counted.

| Triple | Multiplicity | Dimension sum | Signed primary weight |
|---|---:|---:|---:|
| 000 | 1 | 0 | −0.3287867793 |
| 011 | 3 | 0.1789413020 | −0.2333234098 |
| 022 | 3 | 0.2592085843 | −0.08072960191 |
| 112 | 3 | 0.3085455942 | −0.01960062009 |
| 113 | 3 | 0.3903706181 | +0.04418412672 |

There are two logically different stages. At the first stage the four-field **sphere alone** gives $|C_{112}|^2\le0.198933$ and $|C_{113}|^2\le0.952482$. Substituting the first bound into the negative sum gives $B\le0.646739$. Positivity then gives $|C_{113}|^2\le14.638$ from that primary alone. Subtracting the known contributions with descendants gives 2.234 and the order-23 combination gives 1.821. No genus-two datum has entered those sphere inputs.

The second stage adds seven external scalar fields and can use previously inferred bounds from both geometries. Thus the following estimate tests further improvement with correlated inputs. Keep the vacuum and the two known identity couplings. Apply $|C_{112}|^2\le0.194850$ in the last negative contribution. For the positive side keep just the primary term $113$. Rounding outwards gives

$$
  0.04418412\,|C_{113}|^2
  \ \le\ B
  \ \le\ 0.646659.
$$

This gives $|C_{113}|^2\le14.64$. The small weight in front of $113$ explains why this estimate is loose even though the uncertainty in $B$ is tiny.

The next rows of `outputs/feedback/renyi.csv` use progressively more information. The primary terms for all bounded triples give an upper bound of 2.747. Level one improves it to 1.746, total level two to 1.251, and retaining the entire chosen rectangle of chiral levels to 1.247. For $112$ the positive descendants and the negative primary multiply the same square. The evaluation keeps them together when minimizing the sum. For $113$ the whole retained family goes into the denominator. The `coefficient_lo` and `coefficient_hi` columns of the term table are the net weights for this last step.

With the sphere bounds on $113$ restored for accounting, the retained positive contributions are at least 0.631811 in this normalization. All omitted positive terms together have weight in $[0,0.014841]$. The raw residual interval in the CSV extends slightly below zero because it combines bounds on different contributions separately. Nonnegativity permits the lower endpoint to be replaced by zero. The 97.70% fraction is a lower bound, with no statistical confidence level.

### Computing descendant contributions

`src/renyi.py` uses the three local maps $t_i(w)=\omega_i(1-w)^{1/3}$, where $\omega_i$ runs over the cube roots of unity. The coordinate derivatives act on the plane holomorphic three-point function $\prod_{i<j}(t_i-t_j)^{-h_i-h_j+h_k}$, with $k$ the remaining field. Define $b_i=-\omega_i/3$, $B_1=1/3$, $B_2=5/27$ from $t_i=\omega_i+b_iw(1+B_1 w+B_2w^2+\cdots)$, $p_{ij}=h_i+h_j-h_k$, and $d_i=-\sum_{j\ne i}p_{ij}/(\omega_i-\omega_j)$. The normalized level-one vertex is $v_i=2 B_1 h_i+b_i d_i$. The two single-leg level-two vertices are

$$
\begin{aligned}
 v_{i,2}&=(4B_2-B_1^2)h_i+3B_1 b_i d_i
 +b_i^2\sum_{j\ne i}\left(\frac{h_j}{(\omega_i-\omega_j)^2}+
 \frac{d_j}{\omega_i-\omega_j}\right)+c/27,\\
 v_{i,11}&=v_i^2+(6B_2-4B_1^2)h_i+2B_1 b_i d_i
 +b_i^2\sum_{j\ne i}\frac{p_{ij}}{(\omega_i-\omega_j)^2}.
\end{aligned}
$$

The $c/27$ is the Schwarzian contribution. A pair of level-one descendants on different legs has vertex $v_i v_j-p_{ij}b_i b_j/(\omega_i-\omega_j)^2$. Contract the vertices with their conjugates using inverse Gram matrices. At level one the norm is $2h_i$. At level two the Gram matrix in the order $L_{-2},L_{-1}^2$ has diagonal $4h_i+c/2,\ 4h_i(2h_i+1)$ and off-diagonal $6h_i$. Use the tensor product for two different legs and remove every vacuum $L_{-1}$ null state. For wide boxes one can use the positive determinant identity

$$
 \det G=2h\left[16\left(h+\frac{c-5}{16}\right)^2+\frac{(c-1)(25-c)}{16}\right].
$$

Calling the contracted plane contributions $u_1,u_2$, the ratios $1,a_1,a_2$ are the first three coefficients of

$$
 (1+16u_1q+(256u_2-128u_1)q^2)
 (1-8q+44q^2)^{\sum_i h_i-c/8}
 (1-16q+128q^2)^{2c/9-c/8}
 (1+2q)^{16c/9-3c/2}.
$$

The calculation verifies $a_1=\tfrac{8}{27}\sum_{i:h_i>0}(h_j-h_k)^2/h_i$, cyclically, and $a_2=25c/486$ for the vacuum. It keeps the product of both chiral expansions through level two on each side. For $000$ it uses the published coefficients through level six on each side. Thus every omitted term has total level at least three. The mixed chiral product at two retained levels must be included even if its total level exceeds two.

### Higher derivatives and transfer between surfaces

Write $p=5c/36$. On the real slice, crossing makes $(1-w)^{-2p}Z((1+w)/(1-w))$ even in $w$, with the thermal variable measured in units of $\pi$. The odd Taylor coefficients, after removing the common primary weight and descendant exponentials, use

$$
 P_n(X)=-\frac{1}{2\pi}L_n^{2p-1}\big(2\pi(X-c/4)\big),\qquad n=1,3,5,\ldots .
$$

In particular $P_1=X-D_*$. For every linear combination tested in `src/surface.py`, all allowed triples with $D<2.59$ are accounted for. A nonidentity triple with two spinning entries would already be too heavy at this threshold. Odd spin with two identical external scalars is excluded by exchange symmetry. Every other unknown term has $X\ge 2.59$ by the spectrum and the chiral cutoffs.

For a polynomial of degree at most $L$, set $X=2.59+3t/(1-t)$ and multiply by $(1-t)^L$. The resulting degree-$L$ polynomial has Bernstein coefficients $3^j p_j/\binom{L}{j}$ if $p_j$ are its original coefficients in powers of $X-2.59$. Positivity of all Bernstein coefficients on subintervals of $[0,1]$ covers every omitted energy, including the limit $t\to1$. The code verifies the free low triples individually and minimizes over all other bounded variables using outward endpoints. A target is removed from these costs. The procedure can still depend on other sphere intervals obtained with the same correlators, so the resulting comparisons are conditional and correlated.

First apply the sphere inequalities with four external fields. Next use orders 1, 9, 17 and 23 on the Rényi surface to supply a finite upper bound for each charge-allowed triple among the eleven scalars. Then the extra sphere tests may use these intervals as boxes. Replay the same genus-two functionals with the resulting smaller intervals. Every step uses only previously established conditions. The final table records the improvement at each stage, including the possibility that an entire stage leaves the answer unchanged.


## Signed coefficients from real four-point crossing

Choose an orthonormal Hermitian basis for the isolated spinless primaries. Their three-point coefficients are real and symmetric. Changing the sign of a field changes the sign of a cubic according to its number of occurrences. A sign is physical only modulo these field redefinitions. Start by choosing $C_{112},C_{113},C_{124}>0$. The diagonal products fix the signs of $C_{222},C_{233},C_{244},C_{344}$ in this convention. There is one more coupling with a strictly positive squared lower bound among the first four scalars.

### The last sign among the first four

The source `src/sign.py` uses the real correlator $\langle3211\rangle$. At inverse temperature $y$ its direct light products are $C_{223}C_{112}$ and $C_{233}C_{113}$. In the crossed channel at $1/y$ they are $C_{112}C_{113}$ and $C_{124}C_{134}$. In the following formulas the common vacuum factor is divided out. Define

$$
 T_k(y)=(16e^{-\pi y})^{\Delta_k},\qquad
 r_p(y)=y^{-2p}\exp\!\left[\pi c(1/y-y)/12\right],
 \quad p=(2p_1+p_2+p_3)/4 .
$$

Let $R_{ab}(y)$ denote the residual norm of the $ab$ pair after projecting away the specified light states. A lower bound on the product in question is

$$
\begin{aligned}
 T_4(1/y)C_{124}C_{134}\ \ge\
 &\frac{T_3(y)C_{233}C_{113}
       -T_2(y)|C_{223}C_{112}|
       -\sqrt{R_{23}(y)R_{11}(y)}}{r_p(y)}\\
 &{}-T_1(1/y)C_{112}C_{113}
       -\sqrt{R_{12}(1/y)R_{13}(1/y)} .
\end{aligned}
$$

The projection retains primary states only in this test. Any residual state in the even-charge channels has dimension at least 0.917, and any in the odd-charge channels has dimension at least 0.859. These conservative floors include descendants. The table `feedback/sign.csv` gives the temperature that maximizes the tested lower bound and the terms subtracted there. In particular the possible $223$ contribution is retained as an uncertainty.

For a numerical example, take $y=4/5$ and use `outputs/feedback/sign.csv`. The difference of the two terms containing $C_{113}$ is at least 0.37135359. The $223$ uncertainty is at most 0.00044801. The direct and crossed residuals cost at most 0.13235711 and 0.10169482 after rescaling. Even their simultaneous worst case leaves a strictly positive numerator. Dividing by the upper bound 0.77017403 on $T_4(1/y)$ proves $C_{124}C_{134}\ge0.17769$. The two factors can be flipped together by changing the sign of field 4, so individual signs are quoted only after setting $C_{124}>0$.

### Bounding residual norms

For the broader sign calculation in `src/signs.py` retain scalar primaries below 2 and the rectangle of descendants through chiral level two on both sides. The plane Ward matrix is computed directly, followed by the change of variable $z=16q(1-8q+44q^2+\cdots)$ and the pillow factors. On the real axis a scalar block restricted to this subspace equals $T_k(y)(1+b_1q+b_2q^2)^2$, $q=e^{-\pi y}$. The two chiral factors agree for a scalar. This projection is fixed per module, independent of the insertion pairs, so Cauchy–Schwarz also applies after removing it.

Write an identical-pair norm as a retained part $K_{ii}(y)$ plus a remainder $R_{ii}(y)$. The remainder is a positive spectral sum with minimum dimension $d$. In the first-four test $d=0.917$ and in the broader test $d=2$. For a rational $t<1$ put $q_d=\exp[-\pi d(1/t-t)]$. Positivity gives $R_{ii}(1/t)\le q_d R_{ii}(t)$. Insert this in the identical crossing equation and, only when the denominator is strictly positive, use

$$
 R_{ii}(t) \le
 \frac{r_{p_i}(t)K_{ii}(1/t)-K_{ii}(t)}{1-r_{p_i}(t)q_d}.
$$

The retained norm terms use the same squared coefficient at both temperatures. For different fields write $K_{ij}$ for the retained positive norm and $H^{\rm kept}_{ij}$ for the retained signed $iijj$ channel. Crossing and Cauchy–Schwarz give

$$
 R_{ij}(t)\le
 r_{(p_i+p_j)/2}(t)
 \left[H^{\rm kept}_{ij}(1/t)+q_d\sqrt{R_{ii}(t)R_{jj}(t)}\right]-K_{ij}(t).
$$

The right side uses an upper bound on the signed term. For $y\ge t$, transport this estimate by multiplying by $\exp[-\pi(y-t)d_{ij}]$. In the broader test $d_{ij}$ is the minimum of 2 and the first allowed spinning dimension in that channel. This matters for the odd and even spin-one primaries. The final remainder in a mixed four-point amplitude is bounded by $\sqrt{R_{ij}R_{kl}}$. These are estimates on the entire complementary subspace.

### Determining which signs are possible

For the eleven fields we use the two real channels of $\langle ijkl\rangle$ and $\langle ilkj\rangle$. We enumerate the allowed orderings with three or four distinct external fields and evaluate them at $y=1,0.9,0.8,0.7,0.6,0.5,0.45$ and the six nontrivial reciprocals. Every true solution satisfies each of these equations. No interpolation between samples is assumed.

Associate a bit to the sign of each charge-allowed real cubic. The sign of a product is the sum of its bits modulo two. A zero amplitude is allowed either bit. Select independent sign conventions using only already forced nonzero amplitudes. The program reduces products by binary Gaussian elimination using known relative signs. Each real crossing equation is now a sum of signed interval terms and a two-sided interval for the entire remainder. Coefficient endpoints are rounded outwards in units of $10^{-25}$.

For efficiency keep up to nine independent sign combinations, including products dependent on them. Any discarded term is replaced by a symmetric bound of its largest absolute value. Enumerate all words in the kept combinations and discard a word only if its interval excludes zero. The affine relations common to all remaining words are necessary sign relations and can be passed to the next equation. Iterate to closure. The table `sign_checks.csv` records the exact probe, how many words survived and a lower bound on the interval margin for the rejected words. Its sign refers to the convention fixed up to that point. The archive is aligned to the same conventions only after the analysis.

The sign equations can also bound magnitudes. Group contributions by their reduced sign bit mask. If the absolute value of group $j$ is in $[l_j,h_j]$ and the absolute tail is at most $e$, the absolute value of group $i$ is at most $H_i=e+\sum_{j\ne i}h_j$ and at least $\max(0,\max_{j\ne i}(l_j+h_j-H_i))$. Subtract the other terms with the same mask from each of the two sign intervals, intersect with the individual term and bound its absolute value. Dividing by a positive partner lower bound can upper-bound the other amplitude. For a lower bound one divides by the partner upper bound. `src/absolute.py` performs these operations with directed integer arithmetic. It keeps the earlier conservative tail valid while iterating. The contraction tests include synthetic sign choices and repeated indices.

## Testing a proposed selection rule

The internal involution makes $1,4,5,8,12$ odd and $2,3,6,7,10,11$ even. This fixes the ordinary charge zeros. Separately, suppose a second assignment $s_i=\pm1$ **on the six even fields** has the property that $C_{ijk}\ne0$ requires $s_i s_j s_k=+1$. This is a hypothesis to assess after solving crossing. It is not used as an OPE constraint.

Use the 16 distinct neutral triples containing at least two occurrences of field 2 or 3. Only the positive squared lower bounds in this set are used to eliminate sign assignments. Of the 64 assignments there is the trivial one and a single nontrivial possibility, $s_2=s_6=s_{10}=+1$ and $s_3=s_7=s_{11}=-1$. The eight small upper bounds then test its negative side. The ratio in `separation.csv` is the smallest squared lower bound on the positive side divided by the largest squared upper bound on the negative side. It measures separation between two sets of couplings, without reference to an archived fit.

The remaining 40 neutral triples provide a further comparison. The inequalities come from related correlators and share input intervals. These are further necessary conditions, not statistically independent samples. A positive lower bound for a predicted zero would falsify this rule. A bound containing zero only leaves it possible. The file `compared_neutral.csv` checks the resulting labels against the proposed duality selection in the earlier analysis. Their agreement cannot by itself establish a new global symmetry, exact zeros, or an Ising duality defect.

## Reproducibility limits and checks

The replay trusts the stated physics assumptions, the upstream spectral enclosure, the mathematical formulas and the implementation of interval and exact arithmetic. It does not repeat the torus derivation. The base and extended sphere packets are reconstructed without a fitted OPE table. The independent controls test the recursion with two algebraic forms for the residues, the level-two Gram matrix, special equal-leg limits, the fixed-point phases using an exactly factorized correlator, Laguerre polynomials, real-axis norm inequalities, binary sign implications, and cone search examples. The checks are sensitive to particular normalization and sign errors. They do not amount to a formally verified proof assistant implementation.

Finite-spin conclusions concern the specified ordinary primaries. A strictly positive sum of nonnegative entries requires one contributor but need not identify which. Overlapping rank intervals can admit degeneracy. In that case the assignment to individual degenerate states is basis dependent. No assertion of an infinite trajectory or a global twist gap is made here.

