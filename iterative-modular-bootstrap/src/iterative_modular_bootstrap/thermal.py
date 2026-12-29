"""Direct correction proposals for ordinary-torus inequalities.

Nothing in the fee estimate is a certificate.  The returned witness must pass
Proof.run on the full shifted vector. Replay requires no code from this module.
"""

from fractions import Fraction as F

from flint import arb as A
from flint import arb_poly as P

from .common import floor, has_cur, vac
from .proof import Proof, a, bern_coeffs, good_poly, outward

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def shift(w, fee):
    fee = F(fee)
    if fee < 0:
        raise ValueError("A negative fee is not a repair")
    coeff = w["weights"].copy()
    if fee:
        k = -len(w["heat"])
        coeff[k] = str(F(coeff[k]) + fee)
    return dict(w, weights=coeff)


class Sweep:
    """Compute the largest local request for the first thermal weight.

    The ordinary long channel has multiplicity m=1 if j=0 and m=2 otherwise.
    A unit increase contributes
        m (exp(-eta*u) - (2*pi/eta)*exp(-4*pi^2*u/eta)).
    The short channel subtracts the same expression shifted by one.  Match
    the verifier's exponential scaling, Taylor remainder and Bernstein basis.
    """

    def __init__(self, state, w, bits=448, tolerance=F("1e-13"), pad=F("2e-14"), cell_limit=40000):
        if state.get("family", "ordinary") != "ordinary" or state.get("gauge"):
            raise ValueError("Only the ordinary torus has this response")
        if w["kind"] not in ("move", "delta", "moment"):
            raise ValueError("Unsupported objective")
        if not w.get("heat"):
            raise ValueError("No thermal component")
        if tolerance < 0 or pad <= 0 or cell_limit <= 0:
            raise ValueError("Invalid correction parameters")
        self.st = state
        self.pad = F(pad)
        self.base = max(F(0), self.pad - F(w["weights"][-len(w["heat"])]))
        self.p = Proof(state, shift(w, self.base), bits)
        if self.p.pf:
            raise ValueError("Unexpected line kernel")
        self.best = A(0)
        self.tol = a(tolerance)
        self.cells = 0
        self.cap = cell_limit
        self.unit = [A(1), -self.p.b[0] / self.p.mu[0]]
        self.short_unit = [v * (1 - (-t[0]).exp()) for v, t in zip(self.unit, self.p.terms[:2])]

    def thermal(self, j, start, width, short):
        p = self.p
        lam = A(0) if short else p.b[1]
        units = self.short_unit if short else self.unit
        K = 23 if short else p.K
        series = p.series(width, K, not short)
        u = a(start)
        radius = a(width)
        response = P([])
        err = A(0)
        for i, v in enumerate(units):
            rate = lam - p.terms[i][0]
            t = (2 if j else 1) * v * (rate * u).exp()
            model = series[2 + i]
            if model is None:
                response += min(t.lower(), (t * (rate * radius).exp()).lower())
            else:
                poly, rem = model
                response += t * poly
                err += abs(t) * rem
        return response - err.upper()

    def cell(self, j, u, d, depth=0, short=False):
        self.cells += 1
        if self.cells > self.cap:
            raise ArithmeticError("Direct sweep exceeded cell budget")
        p = self.p.local(
            j,
            1,
            u,
            d,
            "short" if short else "long",
            scale=not short,
            order=23 if short else None,
        )
        if good_poly(p):
            return
        # As in Proof.prove_part, endpoints of unresolved long intervals
        # must already be nonnegative beyond depth two. A short interval
        # is checked as a single polynomial.
        if short or depth >= 3:
            q = self.thermal(j, u, d, short)
            degree = max(p.length(), q.length()) - 1
            if degree < 0:
                raise ArithmeticError("Empty local model")
            f, _ = bern_coeffs(p, degree)
            h, _ = bern_coeffs(q, degree)
            # The two coefficient arrays share the same positive factorial
            # factor in every component, so it cancels in each ratio.
            need = A(0)
            end = A(0)
            for k in range(degree + 1):
                b = h[k]
                if not b.is_finite() or not b > 0:
                    raise ArithmeticError("Nonpositive correction direction")
                v = f[k]
                if not v.is_finite():
                    raise ArithmeticError("Nonfinite coefficient")
                if v > 0:
                    continue
                gap = (-v / b).upper()
                if not gap.is_finite():
                    raise ArithmeticError("Nonfinite fee")
                need = max(need, gap)
                if k == 0 or k == degree:
                    end = max(end, gap)
            self.best = max(self.best, end)
            if short or depth >= 17 or need <= self.best + self.tol:
                self.best = max(self.best, need)
                return
        # Split physical cells, never the correction amplitude.
        half = d / 2
        self.cell(j, u, half, depth + 1)
        self.cell(j, u + half, half, depth + 1)

    def propose(self):
        for j in range(self.p.last + 1):
            if has_cur(self.st, j, 1):
                vl, vh = vac(self.st)
                self.cell(j, j + vl, vh - vl, short=True)
            u = floor(self.st, j, 1)
            while u < self.p.R:
                d = min(F(2), self.p.R - u)
                self.cell(j, u, d)
                u += d
        if self.best > 0:
            return self.base + outward(self.best) + self.pad
        return self.base
