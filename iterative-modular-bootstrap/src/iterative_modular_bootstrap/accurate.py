"""Accurate *proposals* for narrow known intervals, independent of the final check.
Assemble the small differences before conversion to binary64. The constant term
must be summed before conversion too. Otherwise cancellation eventually
determines which functionals can be found.
"""

from fractions import Fraction as Q

import numpy as np
from flint import arb as A
from flint import ctx

from .common import symmetry


def value(x):
    q = Q(x)
    return A(q.numerator) / q.denominator


def lag(z, L):
    p = [(-z / 2).exp()]
    if L:
        p.append(p[0] * (A(".5") - z))
    for k in range(1, L):
        p.append(((4 * k + 1 - z * 2) * p[-1] - (2 * k - 1) * p[-2]) / (2 * k + 2))
    return p


def known(st, rows, heat, x, bits=140):
    before = ctx.prec
    ctx.prec = bits
    b = [2 * A.pi(), A.pi() * A(3).sqrt()]
    specs = [[(n, m) for k, n, m, *extra in rows if t == k] for t in [0, 1]]
    deg = [max([0] + [n for n, m in z]) for z in specs]
    h = [(value(y), b[0] ** 2 / value(y), b[0] / value(y)) for y in heat]

    def raw(j, g, u):
        out = []
        for t in (0, 1):
            a = lag(b[t] * (u + j), deg[t])
            v = lag(b[t] * (u - j), deg[t]) if j else a
            f = (
                [a[n] * v[m] + a[m] * v[n] for n, m in specs[t]]
                if j
                else [a[n] * a[m] for n, m in specs[t]]
            )
            if t:
                if j % 2:
                    f = [-p for p in f]
                if g == -1:
                    f = [-2 * p if (n - m) % 3 == 0 else p for p, (n, m) in zip(f, specs[t])]
            out.extend(f)
        out.extend(((-mu * u).exp() - k * (-dual * u).exp()) * (2 if j else 1) for mu, dual, k in h)
        return out

    def at(r, u, idx):
        if idx:
            return raw(r["j"], r["g"], u)
        return [v - a + d for v, a, d in zip(raw(0, 1, u), raw(1, 1, u + 1), raw(0, 1, u + 2))]

    if symmetry(st):
        z = symmetry(st)
        mat = z.matrix(lambda q: (A.pi() * value(q)).cos())
        mult, dual_mult = (
            z.thermal(lambda q: (A.pi() * value(q)).cos())
            if hasattr(z, "thermal")
            else (z.mult, z.den)
        )

        def bulk(k, g, u):
            j = A(k) / z.den
            out = []
            for t in (0, 1):
                p = lag(b[t] * (u + j), deg[t])
                q = lag(b[t] * (u - j), deg[t]) if k else p
                f = (
                    [p[n] * q[m] * a + q[n] * p[m] * d for n, m, a, d in coefs[t, g]]
                    if k
                    else [p[n] * p[m] * a for n, m, a, d in coefs[t, g]]
                )
                if t and z.sign(k, g) < 0:
                    f = [-r for r in f]
                out.extend(f)
            out.extend(
                (mult[g] * (-mu * u).exp() - dual_mult * int(g == 1) * v * (-dual * u).exp())
                * (2 if k else 1)
                for mu, dual, v in h
            )
            return out

        coefs = {
            (t, g): [
                (
                    n,
                    m,
                    mat[z.index(t, n, m), y, g],
                    z.reflect(t, g) * mat[z.index(t, n, m), y, z.parity[g]],
                )
                for r, n, m, y in rows
                if r == t
            ]
            for g in z.labels
            for t in (0, 1)
        }
        parts = list(z.short(0, 1, "vac"))
        for r in st.get("currents", []):
            if r["n"]:
                parts.extend(
                    (k, g, A(r["j"]) / z.den + s, m * r["n"])
                    for k, g, s, m in z.short(r["j"], r["g"], "short")
                )

        def at(r, u, idx):
            if idx:
                return bulk(r["j"], r["g"], u)
            k, g, s, m = parts[0]
            res = bulk(k, g, u + s)
            for k, g, s, m in parts[1:]:
                res = [v + m * w for v, w in zip(res, bulk(k, g, u + s))]
            return res

    total = [A(0)] * (len(rows) + len(h))
    small = []
    for i, r in enumerate(st["known"]):
        lo, hi = value(r["lo"]), value(r["hi"])
        c = (lo + hi) / 2
        mid = at(r, c, i)
        total = [v - r["n"] * p for v, p in zip(total, mid)]
        dif = []
        for t in x:
            if abs(t) < 1.0e-15:
                dif.append([0.0] * len(mid))
            else:
                val = at(r, c + value(float(t)) * (hi - lo) / 2, i)
                dif.append([float((p - q) * r["n"]) for p, q in zip(val, mid)])
        small.append(np.array(dif))
    ctx.prec = before
    return np.array([float(q) for q in total]), small
