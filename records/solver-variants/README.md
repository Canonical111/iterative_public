# Variations on the packaged solver

The [solver](../../iterative-modular-bootstrap/) uses the numerical code from 0.2.1 at commit `c570bdb5f6ce4f259559a4bb3409de4cefc2ff7a`. The release adds an MIT license and updates licensing notices and package metadata. All numerical sources, tests, examples and recorded results match that commit byte for byte.

These diffs preserve case-specific changes. Each applies separately to a clean copy. They do not constitute complete production drivers.

| Patch | Reason |
|---|---|
| [T1-edge.patch](T1-edge.patch) | Permit the endpoint $v=0$ in the closure of a $c>1$ interval for the T₁ low-charge calculation. Includes the Python and MPFR guard changes. |
| [T3-edge.patch](T3-edge.patch) | The restricted initial vacuum move on the SO(3)₇ problem accepts a one-sided interval with endpoint $v=0$. It checks the family, initial state, scalar condition and target. |
| [T1-high-order.patch](T1-high-order.patch) | Extend the MPFR order guard from 128 to 301, handle the projected two-trace system, and allow a count across both charges at fixed spin. |

With $v=(1-c)/12$, a closed interval reaching zero contains the limiting $c>1$ character expressions. An inequality valid on that larger set remains valid for $c>1$. The physical $c=1$ representation theory is outside the claim.

From the repository root, test applicability without changing a file.

```sh
for diff in records/solver-variants/*.patch
do
    patch --dry-run --batch -d iterative-modular-bootstrap -p1 < "$diff"
done
```

For a historical variant use a disposable copy and only the corresponding patch. The high-order checker and the search use the same definition of the projected channels and the joint count. Separate interval arithmetic can catch arithmetic errors but cannot independently confirm those shared assumptions.
