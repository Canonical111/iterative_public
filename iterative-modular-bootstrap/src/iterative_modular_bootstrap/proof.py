"""Arb proof of a cumulative count or a signed displacement, given candidate coefficients.
This verifier has no optimization library, target spectrum or input from a fit.
All hypotheses are in state.json. Intervals are rational, weights exact rationals.
"""

import math
from fractions import Fraction as Q
from functools import lru_cache

from flint import arb as A
from flint import arb_mat as M
from flint import arb_poly as P
from flint import ctx

from .common import floor, has_cur, pieces, sectors, specs, spin, symmetry, vac
from .witness import witness

if not __debug__:
    raise RuntimeError("run without -O")


class LooseEstimate(Exception):
    """A proposal can be dropped before the positivity check."""


def a(x):
    if isinstance(x, A):
        return x
    y = Q(x)
    return A(y.numerator) / y.denominator


def outward(x, d=20):
    y = x.upper()
    assert y.is_finite()
    if y.is_zero():
        return Q(0)
    v = Q((y + abs(y) * A(10) ** (4 - d)).mid().str(d, radius=False))
    assert a(v) > y
    return v


def qsum(v):
    return sum(v, A(0))


def maxabs(v):
    return max([abs(x).upper() for x in v] + [A(0)])


@lru_cache(None)
def setup(li, lr, gauge, bits):
    assert ctx.prec == bits and 1 <= li <= 301 and 0 <= lr <= 301
    bs = 2 * A.pi(), A.pi() * A(3).sqrt()
    mats = []
    for L, b in zip([li, lr], bs):
        x = P([0, b])
        T = M(L + 1, L + 1)
        p, q = P([0]), P([1])
        for k in range(L + 1):
            for t, v in enumerate(q.coeffs()):
                T[k, t] = v
            p, q = q, ((4 * k + 1 - 2 * x) * q - (2 * k - 1) * p) * (A(1) / (2 * k + 2))
        mats.append(T)
    return bs, mats, specs(li, lr, gauge)


def poly_spin(C, V, last):
    # Use y=u-j. Then x=u+j=y+2j. Expand B(x,y) in y,j once.
    d = C.nrows()
    B = V.transpose() * C * V
    T = M(d, d)
    for s in range(d):
        b = P([B[k, s - k] for k in range(s + 1)])(P([1, 2]))
        for k, z in enumerate(b.coeffs()):
            T[s - k, k] = z
    H = T * M([[A(j**k) for j in range(last + 1)] for k in range(d)])
    return [P([H[k, j] for k in range(d)]) * (1 if j else A(1) / 2) for j in range(last + 1)]


def bern_coeffs(poly, d):
    assert poly.length() <= d + 1
    x = poly.coeffs()
    L, inv, top = bern_aux(d, ctx.prec)
    p = P([u * v for u, v in zip(x, L)])
    q = (p * inv).truncate(d + 1)
    return q, top


@lru_cache(None)
def bern_aux(d, bits):
    f = [A(math.factorial(k)) for k in range(d + 1)]
    return f[::-1], P([1 / x for x in f]), [f[k] / f[d] for k in range(d + 1)]


def low_bern(p):
    d = max(0, p.length() - 1)
    q, h = bern_coeffs(p, d)
    coeff = [(q[k] * h[k]).lower() for k in range(d + 1)]
    if not all(x.is_finite() for x in coeff):
        raise ArithmeticError("Nonfinite Bernstein coefficient")
    return min(coeff)


def good_poly(p):
    if p.length() < 1:
        return False
    q, _ = bern_coeffs(p, p.length() - 1)
    return q.length() == p.length() and all(x.is_finite() and x > 0 for x in q.coeffs())


class Proof:
    def __init__(self, st, cand, bits=360):
        witness(st, cand)
        self.st = st
        self.cand = cand
        self.bits = ctx.prec = bits
        li, lr = self.ll = cand["orders"]
        self.l = max(self.ll)
        self.b, mat, rows = setup(li, lr, st["gauge"], bits)
        self.group = symmetry(st)
        self.pf = self.group is not None
        if self.pf:
            assert not st["gauge"]
            z = self.group
            self.mult, self.dual = (
                z.thermal(lambda q: (A.pi() * a(q)).cos())
                if hasattr(z, "thermal")
                else (z.mult, z.den)
            )
            rows = self.group.rows(li, lr, cand["use"])
        self.weights = list(map(a, cand["weights"]))
        self.mu = list(map(a, cand["heat"]))
        assert len(self.weights) == len(rows) + len(self.mu)
        assert all(0 < x < self.b[0] for x in self.mu)
        assert all(x > self.mu[0] for x in self.mu[1:])
        self.coef = self.weights[len(rows) :]
        self.amin, self.amax = map(a, vac(st))
        assert 0 > self.amax and self.amin > -1
        # Unlisted long scalars can reach u0. The threshold for the
        # proof is u >= Delta_min + u0, with Delta_min allowed to be zero.
        assert Q(st["cut"]) > 0 or (Q(st["cut"]) == 0 and st.get("unranked"))
        self.terms = []
        for z, w in zip(self.mu, self.coef):
            self.terms.extend([(z, w), (self.b[0] ** 2 / z, -w * self.b[0] / z)])
        self.bits = bits
        self.kind = cand["kind"]
        self.key = tuple(cand["key"])
        self.sign = cand["sgn"]
        assert self.sign in (-1, 1)
        assert self.kind in ("count", "move", "moment", "current", "delta")
        if self.kind == "current":
            assert self.pf and self.group.channel(*self.key) and has_cur(st, *self.key)
            assert self.key[0] > 0
        if self.kind == "count":
            j, g = self.key
            assert isinstance(j, int) and j >= 0
            if self.pf:
                assert self.group.channel(j, g)
            else:
                assert g in sectors(st)
            self.border = Q(cand["border"])
            if not self.border > floor(st, j, g):
                raise ValueError("Count border must exceed the residual floor")
            if has_cur(st, j, g):
                if not self.border > spin(st, j) + vac(st)[1]:
                    raise ValueError("Count border must include the possible current")
        elif self.kind == "moment":
            from .moments import frame

            self.mid, self.rad = frame(st, self.key)
            assert self.cand["power"] in (1, 2)
        elif self.kind == "delta":
            (k,) = self.key
            assert 1 <= k <= len(st["deltas"]) and "slopes" in cand
            lo, hi = map(Q, st["deltas"][k - 1])
            assert lo < hi
        elif self.kind == "move":
            (k,) = self.key
            assert 0 <= k < len(st["known"])
        self.epsilon = A(0)
        self.radius(rows)
        self.poly = {}
        if self.pf:
            from .zproof import channel_polys

            self.poly = channel_polys(self, rows, mat)
        for t, L in enumerate(self.ll if not self.pf else ()):
            for s in [0, 1] if t and st["gauge"] else [0]:
                C = M(L + 1, L + 1)
                for (v, n, m), x in zip(rows, self.weights):
                    if t != v or int(t and (n - m) % 3 == 0) != s:
                        continue
                    C[n, m] = x
                    C[m, n] = x
                    if n == m:
                        C[m, n] = 2 * x
                self.poly[t, s] = poly_spin(C, mat[t], self.last)
        self.sums = {}
        self.nt = 0
        self.cache = {}
        self.K = max(39, li + 10, lr + 10)

    def radius(self, rows):
        # Bound all high spins at once by the generating function on a circle.
        # |L_n^-1/2(x)e^(-x/2)| is estimated before the spin sum.
        if not self.coef[0] > 0:
            raise ValueError("Need a positive slow thermal weight for the infinite tail")
        b = self.b[1]
        e = self.mu[0]
        # Each entry of the folded derivative matrix is bounded by 2
        # per orientation. zproof.matrices checks this at the active precision.
        if self.pf:
            size = 2 * qsum(abs(w) for w in self.weights[: len(rows)])
        else:
            size = qsum(
                abs(w) * (2 if t and (n - m) % 3 == 0 else 1)
                for (t, n, m), w in zip(rows, self.weights)
            )
        self.size = size
        cand = []
        for k in range(8, 86, 4):
            r = A(k) / 100
            rate = b * (1 - r) / (1 + r)
            if not rate > e:
                continue
            amp = (
                size
                * r ** (-self.l)
                / (1 - r)
                * (-2 * self.b[0] * self.amin * r / (1 - r * r)).exp()
            )
            cand.append((amp, rate))
        # Includes the subtraction of the null representation for a current.
        # Per orientation. For j=1 the two nulls are two scalar copies.
        margin = self.coef[0] * (1 - (-e).exp())
        # Positive direct terms after the first can be dropped, together with
        # the corresponding null. A negative term is least favorable with
        # its null dropped. Every orbit has at most two orientations.
        thermal = [
            (abs(w) * (getattr(self.group, "thermal_cap", self.group.den) if self.pf else 1), z - e)
            for z, w in self.terms[1:]
            if w < 0
        ]
        assert all(w.is_zero() or w > 0 or w < 0 for z, w in self.terms)
        assert all(d > 0 for w, d in thermal)
        rmin = max(9, math.ceil(self.border) + 1 if self.kind == "count" else 9)
        # Include every resolved spin in the finite polynomial array even
        # in an ordinary run where jmax was large in an earlier round.
        previous = self.st["known"] + self.st.get("currents", [])
        rmin = max(rmin, math.ceil(max(spin(self.st, r["j"]) for r in previous)))
        if self.kind == "current":
            rmin = max(rmin, math.ceil(spin(self.st, self.key[0])))
        for R in range(rmin, 450):
            th = qsum(w * (-d * R).exp() for w, d in thermal)
            if not th < margin:
                continue
            pol = min((2 * u * (-(z - e) * R).exp()).upper() for u, z in cand)
            if pol + th < margin:
                break
        else:
            raise ArithmeticError("failed tail, need a larger slow thermal term")
        self.R = R
        self.last = R + 1
        assert self.amin + R + 1 > R
        self.ratio = float((pol + th) / margin)

    def polys(self, j, g):
        if self.pf:
            return self.poly[0, j, g], self.poly[1, j, g] * self.group.sign(j, g)
        p = self.poly[0, 0][j]
        q = self.poly[1, 0][j]
        if self.st["gauge"]:
            q = q + self.poly[1, 1][j] * (1 if g > 0 else -2)
        return (p, q if j % 2 == 0 else -q)

    def short_series(self, z, w, k):
        # exp(z*w*t) for 0<=t<=1 with absolute error bound.
        s = z * w
        seq = [A(1)]
        for i in range(1, k + 1):
            seq.append(seq[-1] * s / i)
        rem = abs(seq[-1] * s) / (k + 1) * max(A(1), s.exp().upper())
        return P(seq), rem

    def series(self, delta, k, scale):
        key = (delta, k, scale)
        if key not in self.cache:
            w = a(delta)
            q = self.b[1] if scale else A(0)
            self.cache[key] = [self.short_series(q - b, w, k) for b in self.b]
            for b, _ in self.terms:
                if abs((q - b) * w) > 18:
                    self.cache[key].append(None)
                else:
                    self.cache[key].append(self.short_series(q - b, w, k))
            self.cache[key].append(self.short_series(q, w, k))
        return self.cache[key]

    def local(self, j, g, start, width, kind="long", rhs=0, scale=False, order=None):
        # Enclosure from below by a polynomial on [0,1].
        k = order or self.K
        H = self.series(width, k, scale)
        c = a(start)
        w = a(width)
        lam = self.b[1] if scale else A(0)
        p = P([])
        err = A(0)
        thermal = [A(0) for _ in self.terms]
        if self.pf:
            orbit = self.group.short(j, g, kind)
            if kind == "vac":
                for row in self.st.get("currents", []):
                    if not row["n"]:
                        continue
                    pos = spin(self.st, row["j"])
                    for kk, gg, d, mu in self.group.short(row["j"], row["g"], "short"):
                        orbit.append((kk, gg, a(pos + d), row["n"] * mu))
        else:
            orbit = pieces(j, g, kind)
        for jj, gg, s, m in orbit:
            x = c + s
            for i, pol in enumerate(self.polys(jj, gg)):
                v = (
                    pol(P([x - (a(spin(self.st, jj)) if self.pf else jj), w]))
                    * m
                    * (lam * c - self.b[i] * x).exp()
                )
                exp, rem = H[i]
                err += qsum(map(abs, v.coeffs())) * rem
                p += v * exp
            multi = m * (2 if jj else 1)
            for i, (b, t) in enumerate(self.terms):
                mult = (self.mult[gg] if i % 2 == 0 else self.dual * int(gg == 1)) if self.pf else 1
                if mult:
                    thermal[i] += (multi * mult) * t * (lam * c - b * x).exp()
        for t, h, (b, _) in zip(thermal, H[2:], self.terms):
            if h is None:
                ends = t.lower(), (t * ((lam - b) * w).exp()).lower()
                if not all(x.is_finite() for x in ends):
                    raise ArithmeticError("Nonfinite thermal term")
                p += min(ends)
            else:
                poly, rem = h
                p += t * poly
                err += abs(t) * rem
        if rhs:
            e, r = H[-1]
            amount = a(rhs) * (lam * c).exp()
            p -= e * amount
            err += abs(amount) * r
        return p - err.upper()

    def known(self):
        # For each known primary subtract a desired affine objective when requested.
        total = A(0)
        slopes = [Q(0)] * len(self.st["known"])
        if "slopes" in self.cand:
            z = list(map(Q, self.cand["slopes"]))
            assert len(z) == len(self.st["deltas"]) < len(slopes)
            slopes[0] = -sum(z)
            for i, (l, h) in enumerate(self.st["deltas"]):
                slopes[i + 1] = z[i]
                t = self.sign if self.kind == "delta" and self.key == (i + 1,) else 0
                total -= a(max(z[i] * Q(l) - t, z[i] * Q(h) + t))
        for i, row in enumerate(self.st["known"]):
            m = row["n"]
            lo = Q(row["lo"])
            hi = Q(row["hi"])
            assert hi >= lo and m >= 1
            target = self.kind == "move" and self.key[0] == i
            if target:
                assert m == 1 and hi > lo
            div = max(1, math.ceil((hi - lo) * 8))
            w = (hi - lo) / div
            bounds = []
            for t in range(div):
                left = lo + w * t
                p = (
                    self.local(row["j"], row["g"], left, w, "vac" if not i else "long", order=23)
                    * m
                )
                if slopes[i]:
                    p += P([a(slopes[i] * left), a(slopes[i] * w)])
                if target:
                    p -= self.sign * P([a((2 * left - hi - lo) / (hi - lo)), a(2 * w / (hi - lo))])
                if self.kind == "moment" and i in self.key:
                    t = P([a((left - self.mid) / self.rad), a(w / self.rad)])
                    p -= self.sign * (t if self.cand["power"] == 1 else t * t) * A(".5")
                lower = low_bern(p)
                if self.cand.get("refine") and hi - lo > Q(1, 100000):
                    # Near the edge a wide Bernstein enclosure can dominate
                    # a tiny admissible budget. Bisect only if the best point
                    # known so far leaves meaningful room for improvement.
                    best = min(p[0].upper(), p(1).upper(), p(A(".5")).upper())
                    if best - lower > A("0.000001"):
                        lower = self.polylower(p, lower, best, 5)
                bounds.append(lower)
            total += min(bounds)
        self.mass = (-total).upper()

    def polylower(self, p, lower, target, depth):
        if depth <= 0 or not target - lower > A("0.000001"):
            return lower
        z = A(".5")
        left = p(P([0, z]))
        right = p(P([z, z]))
        a0, b0 = low_bern(left), low_bern(right)
        if a0 > b0:
            left, right = right, left
            a0, b0 = b0, a0
        top = min(left(z).upper(), right(z).upper(), target)
        a1 = self.polylower(left, a0, top, depth - 1)
        if b0 >= a1:
            return max(lower, a1)
        return max(lower, min(a1, self.polylower(right, b0, top, depth - 1)))

    def prove_part(self, j, g, u, w, rhs, depth=0):
        self.nt += 1
        budget = getattr(self, "proposal_cells", None)
        if budget and self.nt > budget:
            raise ArithmeticError("candidate subdivision limit")
        p = self.local(j, g, u, w, rhs=rhs, scale=True)
        if good_poly(p):
            return
        if depth > 16 or (depth > 2 and (p[0] < 0 or p(1) < 0)):
            raise ValueError(
                f"Continuum positivity failed at channel {(j, g)}, u={u}, width={w}, required {rhs}"
            )
        self.prove_part(j, g, u, w / 2, rhs, depth + 1)
        self.prove_part(j, g, u + w / 2, w / 2, rhs, depth + 1)

    def segment(self, j, g, start, end, rhs):
        while start < end:
            w = min(Q(2), end - start)
            self.prove_part(j, g, start, w, rhs)
            start += w

    def run(self):
        self.known()
        if hasattr(self, "discard_at") and self.mass >= self.discard_at:
            raise LooseEstimate
        st = self.st
        if self.pf:
            keys = self.group.keys(self.last * self.group.den)
        else:
            keys = [(j, g) for j in range(self.last + 1) for g in sectors(st)]
        if self.kind == "count":
            keys.sort(key=lambda p: p != self.key)
        for j, g in keys:
            target = self.kind == "count" and (j, g) == self.key
            beg = floor(st, j, g)
            if has_cur(st, j, g):
                lo, hi = vac(st)
                needed = target or (self.kind == "current" and self.key == (j, g))
                curr = self.local(
                    j,
                    g,
                    lo + spin(st, j),
                    hi - lo,
                    "short",
                    rhs=self.sign if needed else 0,
                    order=23,
                )
                self.nt += 1
                if not good_poly(curr):
                    raise ValueError(
                        f"Current positivity failed at channel {(j, g)} with lower estimate {low_bern(curr)}"
                    )
            if target:
                self.segment(j, g, beg, self.border, self.sign)
                beg = self.border
            self.segment(j, g, beg, Q(self.R), 0)
        return outward(self.mass)
