"""Arb matrices for the Z5 and Z2 vector equations, including fractional spin.
The alternate evaluation uses a second assembly of the finite Fourier sum
and of the homogeneous polynomial in (u,J).
"""

from fractions import Fraction as Q
from functools import lru_cache

from .common import symmetry
from .proof import A, M, P, a, ctx


@lru_cache(None)
def matrices(bits, alternate=False, family="pf5"):
    assert ctx.prec == bits
    mat = _entries(family, alternate)
    if not all(abs(x) <= 2 for x in mat.values()):
        raise ArithmeticError("Cannot prove the derivative matrix bound for the tail")
    return mat


def _entries(family, alternate):
    z = symmetry(dict(family=family))
    d = z.den
    if not alternate:
        return z.matrix(lambda t: (a(t) * A.pi()).cos())
    if hasattr(z, "alternate"):
        return z.alternate(lambda q: (a(q) * A.pi()).cos())
    # Independently enumerate flux/charge pairs by residue, without using
    # the folded row or the product of two cosines.
    mat = {}
    for h in range(5):
        # h=0,1 encodes the even/odd expansion at i.
        for y, (r, s) in z.labels.items():
            for g, (u, v) in z.labels.items():
                entries = []
                for x in range(d):
                    for p in range(d):
                        if not any(
                            (x - i) % d == 0 and (p - j) % d == 0
                            for i, j in (
                                ((u, v),)
                                if family == "zpair"
                                else ((u, v), (v, u), (-u, -v), (-v, -u))
                            )
                        ):
                            continue
                        zeta = Q(h) if h < 2 else Q(r * s + u * v, d) + Q(2 * (h - 2), 3)
                        entries.append((A.pi() * a(zeta - Q(2 * (r * p + s * x), d))).cos())
                mat[h, y, g] = int(g == y) - sum(entries) / d
    return mat


def channel_polys(f, rows, mat, alt=False):
    out = {}
    z = symmetry(f.st)
    Z = matrices(f.bits, alt, f.st["family"])
    for t, L in enumerate(f.ll):
        V = mat[t]
        if alt:
            from .alternative import transforms

            V, T = transforms(L, t, f.bits)
        for g in z.labels:
            C = M(L + 1, L + 1)
            for (tt, l, r, y), w in zip(rows, f.weights):
                if t != tt:
                    continue
                h = z.index(t, l, r)
                C[l, r] += Z[h, y, g] * w
                C[r, l] += Z[h, y, z.parity[g]] * w * z.reflect(t, g)
            B = V.transpose() * C * V
            F = M(L + 1, L + 1)
            for k in range(L + 1):
                if alt:
                    vals = T[k] * M([[B[i, k - i]] for i in range(k + 1)])
                    for j in range(k + 1):
                        F[k - j, j] = vals[j, 0]
                else:
                    line = P([B[i, k - i] for i in range(k + 1)])(P([1, 2]))
                    for j, v in enumerate(line.coeffs()):
                        F[k - j, j] = v
            ks = list(range(z.m[g] % z.den, z.den * f.last + 1, z.den))
            H = F * M([[(A(k) / z.den) ** i for k in ks] for i in range(L + 1)])
            for col, k in enumerate(ks):
                p = P([H[i, col] for i in range(L + 1)])
                if alt and k:
                    p = p(P([A(k) / z.den, 1]))
                out[t, k, g] = p if k else p * A(".5")
    return out
