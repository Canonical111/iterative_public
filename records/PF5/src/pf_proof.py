"""Independent one-functional test for the false PF5 doublet. No search imports.

python pf_proof.py pf5_full.json witness.json
Only python-flint is required. No answers or exact characters are read.
"""

import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

from flint import arb as R
from flint import arb_poly as P
from flint import ctx

if not __debug__:
    raise RuntimeError("assertions must be enabled")


def up(x):
    return abs(x).upper()


def decimal(x, positive=True):
    """Return a strict outward decimal bound on a nonzero real ball."""
    v = x.upper() if positive else x.lower()
    sign = 1 if positive else -1
    if v == 0:
        return "0"
    s = (v + sign * abs(v) * R("1e-37")).mid().str(40, radius=False)
    assert sign * R(s) > sign * v
    return s


def laguerre(n):
    # [x^k] L_n^(-1/2)(x) = (-1)^k binom(n - 1/2,n-k) / k!
    term = R((-1) ** n) / math.factorial(n)
    a = [term]
    for k in range(n, 0, -1):
        term = -term * (2 * k - 1) * k / (2 * (n - k + 1))
        a.append(term)
    return P(a[::-1])


def rows(li, lr):
    # Ordinary S and ST. No equations with a symmetry insertion.
    for t, L in enumerate((li, lr)):
        for k in range(L + 1):
            for m in range(k // 2 + 1):
                n = k - m
                if (t == 0 and k % 2 == 1) or (t == 1 and (n - m) % 3 != 0):
                    yield t, n, m


class Test:
    def __init__(self, seed, answer):
        assert seed["cut"] == "10" and seed["c"] == "1.145" and seed["radius"] == "0.005"
        assert len(seed["levels"]) == 117 and seed["currents"] == [[3, 1], [4, 1], [5, 1], [8, 1]]
        assert seed["levels"][0] == dict(slot=1, center="0.115", radius="0.005", J=0, multiplicity=2)
        assert seed["levels"][1] == dict(slot=2, center="0.170", radius="0.010", J=0, multiplicity=2)
        self.slot = answer["slot"]
        assert self.slot in (1, 2)
        field, lo, hi = {1: ("first", "0.115", "0.116"), 2: ("second", "0.162", "0.163")}[self.slot]
        assert set(answer) == {field, "slot", "li", "lr", "eta", "coefficients"}
        new, half = answer[field]
        assert Q(new) - Q(half) == Q(lo) and Q(new) + Q(half) == Q(hi)
        self.limits = (lo, hi)
        self.seed = seed
        self.target = (R(new), R(half))
        self.mu = R(answer["eta"])
        self.beta = [2 * R.pi(), R.pi() * R(3).sqrt()]
        assert 0 < self.mu < 2
        ds = (answer["li"], answer["lr"])
        order = max(ds)
        self.lag = [laguerre(n) for n in range(order + 1)]
        self.z = list(zip(rows(*ds), map(R, answer["coefficients"]), strict=True))
        self.shift = (1 - R(seed["c"])) / 12
        self.w0 = R(seed["radius"]) / 12
        self.umin = self.shift - self.w0
        self.stop = 50
        self.order = order
        self.terms = 64
        assert self.umin > -1 and (min(self.beta) - self.mu) * self.stop > order
        self.cache = {}
        self.expansions = {}

    def poly(self, j):
        # Polynomials in the absolute energy for the average of two orientations.
        if j not in self.cache:
            a = [P([]), P([])]
            for t, b in enumerate(self.beta):
                left = [v(P([b * j, b])) for v in self.lag]
                right = [v(P([-b * j, b])) for v in self.lag]
                for (u, n, m), z in self.z:
                    if t == u:
                        a[t] += (left[n] * right[m] + left[m] * right[n]) * (z * ((-1) ** (t * j)) / 2)
            self.cache[j] = a
        return self.cache[j]

    def expand(self, j, center, r, weight=False):
        """Taylor polynomial plus an absolute bound on all remaining terms."""
        p = P([])
        err = R(0)
        for t, (a, b) in enumerate(zip(self.poly(j), self.beta)):
            rate = b - self.mu if weight else b
            key = (t, weight)
            if key not in self.expansions:
                self.expansions[key] = P(
                    [(-rate) ** k / math.factorial(k) for k in range(self.terms + 1)]
                )
            q = a(P([center, 1])) * (-rate * center).exp()
            p += q * self.expansions[key]
            rem = (rate * r) ** (self.terms + 1) * (rate * r).exp() / math.factorial(self.terms + 1)
            err += P([abs(v) for v in q.coeffs()])(r) * rem
        return p, up(err)

    def listed(self):
        # The two vacuum nulls have opposite spins. All terms are per trace.
        yield 0, 0, 1, self.shift, self.w0
        yield 0, 1, -2, self.shift + 1, self.w0
        yield 0, 0, 1, self.shift + 2, self.w0
        for k, x in enumerate(self.seed["levels"], 1):
            assert x["slot"] == k
            c, r = self.target if k == self.slot else (R(x["center"]), R(x["radius"]))
            j = x["J"]
            assert j < c - r and c + r < 10
            yield k, j, x["multiplicity"] * (2 if j else 1), self.shift + c, self.w0 + r
        for j, n in self.seed["currents"]:
            yield 0, j, 2 * n, self.shift + j, self.w0
            yield 0, j - 1, -2 * n, self.shift + j + 1, self.w0

    def far(self):
        # For E >= 50 and J <= E - umin, |E +/- J| <= 2 E - umin.
        # Every positive monomial times exp(-(b-mu) E) decreases there.
        bounds = []
        for t, b in enumerate(self.beta):
            x = (2 * self.stop - self.umin) * b
            vals = [P([abs(v) for v in p.coeffs()])(x) for p in self.lag]
            total = sum(abs(z) * vals[n] * vals[m] for (u, n, m), z in self.z if u == t)
            bounds.append(total * ((self.mu - b) * self.stop).exp())
        return up(sum(bounds))

    def mass(self):
        # Use a deliberately weak bound from a single thermal S relation.
        inv = 4 * R.pi() ** 2 / self.mu
        t = 2 * R.pi() / self.mu
        upper = R(0)
        for k, j, n, e, r in self.listed():
            if n > 0:
                upper += n * (-inv * (e - r)).exp()
        denom = 1 - (-self.mu).exp() - t * ((self.mu - inv) * (10 + self.umin)).exp()
        assert denom > 0
        return up(t * upper / denom)

    def tail(self):
        # Cover the whole continuous energy domain with intervals of width 1/4
        # then the half-line. Only spins 0 through 50 are possible below E=50.
        bound = self.far()
        far = bound
        radius = R(1) / 8
        boxes = 0
        for j in range(self.stop + 1):
            start = max(10, j)
            for i in range(4 * (self.stop - start) + 1):
                c = start + self.umin + (2 * i + 1) * radius
                p, r = self.expand(j, c, radius, True)
                local = up(P([abs(v) for v in p.coeffs()])(radius) + r)
                bound = max(bound, local)
                boxes += 1
            assert c + radius > self.stop
        # A current with its level-one null costs at most 1+exp(-mu) times this.
        mass = self.mass()
        return up(mass * bound * (1 + (-self.mu).exp())), boxes, far, bound, mass

    def run(self):
        value = R(0)
        other = R(0)
        nonlinear = R(0)
        shift_slope = R(0)
        target = None
        for k, j, n, e, r in self.listed():
            p, rem = self.expand(j, e, r)
            value += n * p[0]
            shift_slope += n * p[1]
            if k == self.slot:
                target = n * p[1]
            elif k:
                other += abs(n * p[1]) * R(self.seed["levels"][k - 1]["radius"])
            nonlinear += abs(n) * (P([abs(v) for v in p.coeffs()[2:]])(r) * r * r + rem)
        other += abs(shift_slope) * self.w0
        assert abs(target) > 0
        x, r = self.target
        tail, nbox, far, peak, mass = self.tail()
        budget = (other + nonlinear + tail) / abs(target)
        m = x - value / target
        gap = x - r - (m + budget) if self.slot == 1 else m - budget - (x + r)
        detail = dict(
            equations=len(self.z),
            bits=ctx.prec,
            bins=nbox,
            old_lo=self.limits[0],
            old_hi=self.limits[1],
            forced_lo=decimal(m - budget, False),
            forced_hi=decimal(m + budget),
            separation=decimal(gap, False),
            other_dimensions=decimal(other / abs(target)),
            nonlinear=decimal(nonlinear / abs(target)),
            tail=decimal(tail / abs(target)),
            mass=decimal(mass),
            above_50=decimal(far),
            max_weighted=decimal(peak),
        )
        print(json.dumps(detail, indent=2), flush=True)
        assert gap > 0
        return detail


if __name__ == "__main__":
    ctx.prec = 1024
    d = Test(*(json.loads(Path(x).read_text()) for x in sys.argv[1:3])).run()
    if len(sys.argv) > 3:
        Path(sys.argv[3]).write_text(json.dumps(d, indent=2) + "\n")
