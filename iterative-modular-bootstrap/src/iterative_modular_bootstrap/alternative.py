"""An alternative assembly of all candidate polynomials.

The search verifier uses the three-term Laguerre recurrence, homogeneous
translation in twist and a composition of univariate polynomials. Here use
the generalized binomial formula for the coefficients, expand products in
powers of shifted energy u and spin by an integer recurrence, and translate
to u-j last. The sign enclosure procedure is shared. Check every coefficient
and redo the entire infinite-domain test with these new polynomials.
"""

import math
from fractions import Fraction as Q
from functools import lru_cache

from .common import symmetry
from .proof import A, M, P, Proof, a, ctx, low_bern


@lru_cache(None)
def transforms(L, t, bits):
    assert ctx.prec == bits
    beta = A.pi() * (2 if t == 0 else A(3).sqrt())
    # [x^k] L^(-1/2)_n(beta x) = binomial(n-1/2,n-k)(-beta)^k/k!
    V = M(L + 1, L + 1)
    for n in range(L + 1):
        z = A(math.comb(2 * n, n)) / 4**n
        for k in range(n + 1):
            V[n, k] = z
            z = -2 * beta * (n - k) * z / ((k + 1) * (2 * k + 1))
    # [z^m] (1+z)^i(1-z)^(n-i) via its differential equation
    polys = []
    for n in range(L + 1):
        T = M(n + 1, n + 1)
        for i in range(n + 1):
            prev, cur = 0, 1
            for m in range(n + 1):
                T[m, i] = cur
                num = (2 * i - n) * cur - (n - m + 1) * prev
                assert num % (m + 1) == 0
                prev, cur = cur, num // (m + 1)
        polys.append(T)
    return V, polys


def alternate(L, t, par, gauge, weights, last):
    V, T = transforms(L, t, ctx.prec)
    C = M(L + 1, L + 1)
    for degree in range(0 if t else 1, L + 1, 1 if t else 2):
        for right in range(degree // 2 + 1):
            left = degree - right
            own = t and (left % 3 == right % 3)
            if own and not gauge:
                continue
            z = next(weights)
            r = 1 if own else 0
            if par != r:
                continue
            C[left, right] += z
            C[right, left] += z
    H = V.transpose() * C * V
    F = M(L + 1, L + 1)
    for k in range(L + 1):
        h = T[k] * M([[H[i, k - i]] for i in range(k + 1)])
        for j in range(k + 1):
            F[k - j, j] = h[j, 0]
    B = F * M([[j**k for j in range(last + 1)] for k in range(L + 1)])
    out = []
    for j in range(last + 1):
        p = P([B[k, j] for k in range(L + 1)])
        if j:
            out.append(p(P([j, 1])))
        else:
            out.append(p * A(".5"))
    return out


def assemble(f):
    li, lr = f.ll
    g = f.st["gauge"]
    if f.pf:
        from .zproof import channel_polys

        coeff = channel_polys(f, symmetry(f.st).rows(li, lr, f.cand["use"]), [None, None], True)
        assert f.poly.keys() == coeff.keys()
        for k, p in f.poly.items():
            assert all(z.contains(0) for z in (p - coeff[k]).coeffs())
        f.poly = coeff
        return
    vals = list(map(a, f.cand["weights"]))
    w = iter(vals)
    v0 = alternate(li, 0, 0, g, w, f.last)
    rho = list(w)
    v1 = alternate(lr, 1, 0, g, iter(rho), f.last)
    alt = {(0, 0): v0, (1, 0): v1}
    if g:
        alt[1, 1] = alternate(lr, 1, 1, g, iter(rho), f.last)
    assert f.poly.keys() == alt.keys()
    for key, V in f.poly.items():
        for p, q in zip(V, alt[key], strict=True):
            h = p - q
            assert all(x.contains(0) for x in h.coeffs())
    f.poly = alt


def refined(p):
    # A priority refinement independent of the search recursion. Only
    # split the leaf with the weakest Bernstein lower bound, to depth 6.
    active = [(low_bern(p), 0, p)]
    while True:
        idx = min(range(len(active)), key=lambda j: active[j][0])
        bottom, d, f = active.pop(idx)
        if d == 6:
            return bottom
        if min(f[0].upper(), f(1).upper()) - bottom < A("1e-38"):
            return bottom
        for t in (0, 1):
            g = f(P([A(t) / 2, A(1) / 2]))
            active.append((max(bottom, low_bern(g)), d + 1, g))


class Recheck(Proof):
    def known(self):
        # Construct the objective once in the unscaled u coordinate.
        # Translate it separately into every cell, with no common flag
        # for refinement and the identity of the designated operator.
        total = A(0)
        z = list(map(Q, self.cand.get("slopes", [])))
        if self.kind == "delta" and len(z) != len(self.st["deltas"]):
            raise ValueError("Missing dimension multipliers")
        if z:
            assert len(z) == len(self.st["deltas"]) < len(self.st["known"])
            for k, (c, (l, h)) in enumerate(zip(z, self.st["deltas"]), 1):
                mid = (Q(h) + Q(l)) / 2
                rad = (Q(h) - Q(l)) / 2
                offset = self.sign if self.kind == "delta" and self.key == (k,) else 0
                total += a(c * mid + abs(c * rad + offset))
        for i, row in enumerate(self.st["known"]):
            lo, hi = map(Q, [row["lo"], row["hi"]])
            assert hi >= lo and row["n"] == 1
            objective = P([])
            u = P([0, 1])
            if self.kind == "move" and self.key == (i,):
                assert hi > lo
                objective = (2 * u - a(hi + lo)) * (a(self.sign) / a(hi - lo))
            elif self.kind == "moment" and i in self.key:
                y = (u - a(self.mid)) * (1 / a(self.rad))
                objective = (y ** self.cand["power"]) * (A(self.sign) / 2)
            if z and i <= len(z):
                objective += u * a(sum(z) if not i else -z[i - 1])
            count = max(1, math.ceil(8 * (hi - lo)))
            width = (hi - lo) / count
            minima = []
            for n in range(count):
                x = lo + n * width
                p = self.local(row["j"], row["g"], x, width, "long" if i else "vac", order=23)
                p -= objective(P([a(x), a(width)]))
                if self.cand.get("refine") and hi - lo > Q(1, 100000):
                    minima.append(refined(p))
                else:
                    minima.append(low_bern(p))
            total -= min(minima)
        self.mass = total.upper()


def test(args):
    st, item, bits = args
    w = item["witness"]
    f = Recheck(st, w, bits)
    assemble(f)
    v = f.run()
    if not f.mass < a(item["upper"]):
        raise ArithmeticError(
            f"Upper bound {item['upper']} not established for {w['key']}. Recomputed {v}"
        )
    return f.nt, f.R
