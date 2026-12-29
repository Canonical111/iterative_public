# How the second checker establishes a bound

Read this with the [run instructions](README.md). The checker takes a proposed linear functional and an upper bound. Its task is to justify the entire implication from the starting assumptions to each subsequent interval. Any successful derivation of a sufficiently strong bound suffices. The optimum of the search problem plays no role.

## 1. The prior

Assume a compact unitary bosonic CFT, one vacuum, equal left and right central charges $1<c<2$, full modular invariance, integral bulk spin, parity and nonnegative integer multiplicities. Line plans also impose the indicated modular representation, reflection and integrality in the defect channels. No uniform positive twist gap is needed.

Let $J=h-\bar h$, $\Delta=h+\bar h$, $v=(1-c)/12$ and $u=\Delta+v$. A slot represents one long scalar or a pair at spins $\pm |J|$. In a projected trace, use the positive-spin label for the pair. For each supplied scalar the plan requires one copy in a closed dimension interval. All remaining scalars in each supplied sector have a specified lower cutoff, which can equal the endpoint of the last interval. Thus a cutoff of 2 alone says nothing extra about a spin-one primary. Degeneracies are allowed.

The initial state has a vacuum interval for $v$ and one interval for each $u_i=v+\Delta_i$. `logic.initial` checks these values against the external plan, including spin, sector, multiplicity, order, cutoffs and absence of earlier inferences. When `coupled` is enabled, explicit bands for $\Delta_i$ are kept through the calculation. Otherwise the independent shifted intervals are a relaxation. A residual state must have $u\ge v_{\min}+|J|$, or $u\ge v_{\min}+\text{cut}_g$ for a scalar. Additional proved floors strengthen this condition.

## 2. Independent construction of the crossing rows

For $\tau=x+iy$ use the reduced trace $\sqrt y\,|\eta(\tau)|^2 Z$. Each long orientation contributes

$$
\sqrt y\,e^{-2\pi y u + 2\pi i xJ}.
$$

At a fixed point $\tau_0$, put $w=(\tau-\tau_0)/(\tau-\bar\tau_0)$ and $\beta=2\pi\operatorname{Im}\tau_0$. Divide out the rotation-invariant factor $\sqrt{\operatorname{Im}\tau_0(1-|w|^2)}$. The holomorphic part of the resulting generating function, after removal of the value of the exponential at the center, is

$$
 (1-w)^{-1/2}\exp\!\left[-\beta(u+J)\frac{w}{1-w}\right].
$$

The antiholomorphic part has $J\mapsto-J$. The coefficient at degree $n$ in the first series is $L_n^{-1/2}(\beta(u+J))$. The implementation constructs its coefficients from the even Hermite polynomial,

$$
 L_n^{-1/2}(x)=\frac{(-1)^n}{4^n n!}H_{2n}(\sqrt x)
 =\sum_{k=0}^n\frac{(-1)^k(2n)!}{4^{n-k}n!(n-k)!(2k)!}\,x^k .
$$

The coefficient is rational, even for a negative argument. `characters.hpp` transforms the two chiral bases first. It substitutes $z=u-|J|$ and $z+2|J|$ in a triangular polynomial afterwards.

At $i$ the generator $S$ rotates $w$ by $-1$. At $\rho=(-1+i\sqrt3)/2$, $ST$ rotates it by $e^{-2\pi i/3}$. The angular rows are ordered by increasing total degree $n+m$, then increasing $m$, with $n\ge m$. For the invariant trace the nontrivial rows have odd $n+m$ at $i$ and $n-m\not\equiv0\pmod3$ at $\rho$. At $i$ take $\beta=2\pi$ and at $\rho$ take $\beta=\sqrt3\pi$ with an additional $(-1)^J$. In both cases the exponential is $e^{-\beta u}$.

### Line sectors and spin

Let $s_g$ denote a fixed lift of the spin in sector $g$, so $J-s_g$ is integral. The integer spin numerator in the record is `j` with denominator $d$ set by the family. If $S$ mixes the sectors, apply the following real rows to the coefficient vector. The `use` arrays select the output label $a$ for each of the two or three phases.

$$
 D^{i}_{ag}=\delta_{ag}-(-1)^{n+m}S_{ag},
 \qquad
 D^\rho_{ag}=\delta_{ag}-S_{ag}
 \cos\!\left(\pi(s_a+s_g)+\tfrac{2\pi}{3}(n-m)\right).
$$

Indeed the phase at the center of the second expansion is $e^{-i\pi s_g}(-1)^{J-s_g}$. On the transformed side the $T$ factor multiplies this by $e^{2\pi i s_g}$. Moving the common rotation and output phase to the right and taking real parts gives $D^\rho$. In the polynomial multiply by $(-1)^{J-s_g}$ at $\rho$. The negative-spin orientation uses the reflected sector and reversed chiral arguments. The relative sign for that orientation is $(-1)^{s_g+s_{\bar g}}$. A scalar contributes once.

* For `ordinary`, $d=1$ and $S=1$.
* For `so37`, $d=9$. Use pairs $(a,b)$ from the ordered list $(0,3,1,2)$. The four diagonal labels $1,L,M,N$ come first, then all off-diagonal pairs in nested order. Reflection interchanges the pair. The lift is $[a(a+1)-b(b+1)]/9$. With $U_{ab}=\frac23\sin(\pi(2a+1)(2b+1)/9)$, use $S=U\otimes U$. The interpretation assumes the proposed unitary $SO(3)_7$ lines.
* For `zpair`, `z2` and `pf5`, use the nonanomalous cyclic representation with $d=2,2,5$, respectively. In flux and charge coordinates $(a,b)$, $s=ab/d$. For the row $(a,b)$ and column orbit $\mathcal O$, sum $d^{-1}\cos(2\pi(ay+bx)/d)$ over $(x,y)\in\mathcal O$. Reflection changes $b$ to $-b$. The orbits identify simultaneous negation and, for the self-gauged systems, interchange of flux and charge.
* The paired labels $1,-1,3,2$ correspond to $(0,0),(0,1),(1,0),(1,1)$. The parent uses $1,-1$ and its gauging uses $1,3$. Label 2 is auxiliary. The self-gauged order-two case identifies $-1$ with $3$. At order five the representatives in label order are $(0,0),(0,1),(0,2),(1,1),(1,-1),(2,2),(2,-2),(1,2),(1,-2)$.

### Thermal rows and short characters

The imaginary-axis $S$ equation projected onto the vacuum label $0$ gives the row at $0<\mu<2\pi$,

$$
 K_g(\mu,u)=\frac{S_{0g}}{S_{00}} e^{-\mu u}
 -\frac{2\pi}{\mu S_{00}}\,\delta_{g0}\,e^{-4\pi^2u/\mu}.
$$

Here $0$ denotes the vacuum sector, file label 1. For orbit-folded matrices $S_{0g}/S_{00}$ is the orbit size. These rows come last, in increasing `heat` order. The positive coefficient of the slowest exponential is essential to the proof at infinity.

Write $F_g(u,J)$ for the response after summing orientations. Multiplication by $(1-q)(1-\bar q)$ for the vacuum gives $F_0(v,0)-F_0(v+1,1)+F_0(v+2,0)$. A chiral pair at $J>0$ contributes $F_g(v+J,J)$ minus the level-one null at $u=v+J+1$ and spin $|J-1|$. Reflect its label if $J<1$ and subtract two scalar copies at $J=1$. The same formula is used for independently counted currents and possible unobserved short states.

## 3. What one inequality proves

Write $F$ for the weighted sum of the crossing rows and $G$ for a signed objective. Split both into known terms, including the vacuum and any resolved currents, and the remaining unknown terms. By modular crossing $\sum F=0$. If $F\ge G$ on every remaining allowed state, including possible currents, then

$$
 \sum G \le \sum_{\rm known}(G-F).
$$

For a movement, $G$ is the signed coordinate of the requested interval rescaled to $[-1,1]$. For a moment, use the signed average of the first or second powers of two coordinates rescaled on the **same hull**. A direct dimension objective uses a rescaled $\Delta_i$. For the residual count through $b$, take $G=1$ on the selected states at $u\le b$ and zero elsewhere. For a lower count use $G=-1$ only at $u<b$. The code checks both inequalities at the border. A current target acts on short pairs alone.

With coupled inputs add $\sum_k\lambda_k (u_k-v-\Delta_k)$ to $F$. This vanishes for any physical choice. In the upper bound on $G-F$, the $\Delta_k$ term then has maximum

$$
 \max\{\lambda_k\Delta_k^- - d_k,\ \lambda_k\Delta_k^+ + d_k\},
$$

where $d_k$ is the sign of a direct dimension objective and zero otherwise. The remaining computation minimizes $F-G$ separately on each shifted known band, adding $\lambda_k u_k$ there and $-(\sum_k\lambda_k)v$ on the vacuum. Any resolved currents are included in that same vacuum function. Independent extrema can weaken an inequality while preserving its validity. Require the upward-rounded result to be no larger than the recorded upper bound rounded **down**.

## 4. Proof over every finite interval

The C++ worker uses GMP rationals and closed intervals with MPFR endpoints. All elementary operations round outwards. The trigonometric functions are evaluated at one endpoint with a Lipschitz enclosure for the rest. MPFR range failures, invalid values, unknown sectors, unsupported objectives or an exhausted subdivision budget stop verification. A search tolerance can trigger further refinement but can never excuse a negative sign.

Each function is a sum of polynomial times exponential terms in $z=u-|J|$. On a cell $z=m+h t$, $|t|\le1$, first translate each polynomial. For a sign test one may remove a positive common exponential by multiplying the sum by $\exp(2\pi h t)$. A minimum on a known band retains the original scale.

For a term $(\sum_i a_i t^i)e^{dt}$, compute the coefficients through degree $D$ with interval arithmetic. Choose $M\ge |d|$. The magnitude of the discarded series is bounded by $E |t|^{D+1}$ with

$$
 E=\sum_i |a_i|\left[e^M-\sum_{k=0}^{D-i}\frac{M^k}{k!}\right].
$$

An empty sum contributes zero. Bound the exponential upward and the finite positive sum downward. Add these errors across all terms. For each of $t=x$ and $t=-x$, $0\le x\le1$, take the lower endpoint of every resulting coefficient and subtract $E x^{D+1}$. This gives a real lower polynomial $p$ on the entire half-cell.

For a lower polynomial of degree $N$, if all coefficient partial sums $A_k$ are nonnegative, summation by parts gives $p(x)=(1-x)\sum_{k<N}A_kx^k+A_N x^N\ge0$. Otherwise, on $[a,b]\subseteq[0,1]$ compute an upper bound $M_2\ge\max(0,\sup p'')$ by directed Horner evaluation. For lower bounds $A,B$ on the endpoints, use

$$
 p((1-y)a+yb) \ \ge\ (1-y)A+yB-Cy(1-y),\qquad C=\tfrac12 M_2(b-a)^2 .
$$

This follows by subtracting the quadratic and using concavity. Its minimum is $\min(A,B)$ if $C\le |A-B|$, and $\min(A,B)-(C-|A-B|)^2/(4C)$ otherwise. The checker bisects when necessary. For known bands the tolerances $10^{-29}$ and $10^{-43}$ control the effort spent minimizing the lower bound. Acceptance always uses the resulting enclosure, including the entire error. A cell with an inconclusive sign is subdivided or rejected.

## 5. The unbounded region

The first thermal coefficient is positive. Write $\mu$ for its exponent and $a_g$ for its coefficient in sector $g$. After division by $e^{-\mu u}$, a common lower bound for its long and short contributions per orientation is

$$
 A=\min_g\left[a_g-e^{-\mu}\max(a_g,a_{\bar g})\right]>0.
$$

For every faster thermal rate $\lambda$, let $H_\lambda$ bound its absolute coefficient in any sector. For an angular site $\beta$ of total order $L_\beta$, let $W_\beta$ bound the sum of absolute projected weights including both orientations before cancellations.

The absolute coefficients of $L_n^{-1/2}(x)$ are bounded by those of $B_n(x)=\sum_{k=0}^n\binom nk x^k/k!$. Vandermonde's identity gives $B_n(X)B_m(Y)\le B_{n+m}(X+Y)$ for $X,Y\ge0$. Unitarity and $c<2$ imply $|u+J|+|u-J|\le2(u+1/12)$ for $u\ge1$. The null term at $u+1$ obeys the same estimate at its own energy.

Choose an integer $R\ge1$ beyond the count border or the targeted current, with $(\beta-\mu)R\ge L_\beta$ at each site. For every $u\ge R$, the ratio of the polynomial majorant at $u$ to that at $R$ is bounded by $(u/R)^{L_\beta}$. Exponential decay therefore bounds the entire product by its value at $R$. The worker requires the strict inequality

$$
 2\sum_\beta W_\beta B_{L_\beta}\!\left(2\beta(R+1/12)\right)e^{-(\beta-\mu)R}
 +4\sum_{\lambda>\mu} H_\lambda e^{-(\lambda-\mu)R}< A.
$$

The first factor of two covers a possible short subtraction. The factor of four covers two orientations and a null in the thermal sum. This proves positivity for **all** higher energies and spins, including any currents there. Below $R$ enumerate every allowed sector and spin with $|J|+v_{\min}\le R$. The optimization grid, saved tail radius and saved minimum are unnecessary.

## 6. Propagating certified inequalities

The Python front end redoes the implications with exact fractions.

1. Given $sN\le U$ for an integer count and $s=\pm1$, use $sN\le\lfloor U\rfloor$. Reject incompatible counts on nested prefixes. If a short multiplicity is removed, both bounds must force it. Subtract it only where the endpoint information permits. This preserves conservative open and closed counts.
2. For residual rank $k$ in a channel, a closed upper count below $k$ raises its lower edge. An open lower count at least $k$ lowers its upper edge. The next rank's lower edge bounds the residual floor. A closed prefix of length $k$ can contain indistinguishable ranks. The checker verifies all inserted ranks, their order, prefix flags and the floors even on channels with no insertions.
3. For a pair of ordered ranks with normalized coordinates $x\le y$, bound $m=(x+y)/2$ and $q=(x^2+y^2)/2$. Then $x,y=m\mp\sqrt{q-m^2}$. Intersect with the original bands using a rational square-root enclosure from integer square roots. This step depends on established rank order within one channel.
4. For a coupled band $D_k$ on $\Delta_k$, intersect the vacuum with every difference $u_k-D_k$. Intersect the shifted slots with $v+D_k$ and $D_k$ with $u_k-v$. The same $v$ enters every band.
5. Every reported successor must contain the independently implied intervals, preserve earlier ranks and cutoffs, and stay within earlier enclosures for existing slots. A weaker valid successor is allowed. Only the checked successor becomes the next input. The final state must agree with the resulting chain.

For a claimed contradiction, the checker re-derives an empty interval or an inconsistent count using the validated inequalities for that very state. No search failure, missing file, state mismatch or proof-limit error constitutes an exclusion.

## 7. From the state to a table

`snapshot.py` checks the historical files separately, after the chain passes. For each shifted interval $[l,r]$ it forms $[l-v_{\max},r-v_{\min}]$, imposes unitarity, scalar bands or the residual gap as applicable, and orders the bounds within a sector. A rank counts as separated only when both neighboring bands or the residual floor leave a strict gap. The complete-spectrum threshold starts at the smallest residual floor and moves down to the lowest edge of any band straddling it until none remain. Counts use the strict threshold.

The table checker reconstructs outward rounding to 28 significant digits using integer comparisons. It checks the recorded fitted decimals for inclusion, including the T₄ and T₅ shared even trace. The comparison decimals remain external observations. Their physical accuracy cannot follow from verifying the inequalities.
