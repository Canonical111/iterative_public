"""Floating point search rows with charge and flux resolved."""

import math

import numpy as np
from scipy import linalg

from .common import symmetry
from .design import lag


class Kernel:
    def __init__(self, f):
        z = self.z = symmetry(f.st)
        self.heat = f.heat
        self.multipliers, self.dual = (
            z.thermal(lambda q: math.cos(math.pi * float(q)))
            if hasattr(z, "thermal")
            else (z.mult, z.den)
        )
        self.currents = f.st.get("currents", [])
        self.mat = A = z.matrix(lambda x: math.cos(math.pi * float(x)))
        # Only the selected rows enter a witness. All the possible choices
        # are valid constraints irrespective of numerical rank.
        self.use = []
        for h in range(5):
            rows = np.asarray([[A[h, y, g] for g in z.labels] for y in z.labels])
            _, r, n = linalg.qr(rows.T, pivoting=True, mode="economic")
            self.use.append(
                [list(z.labels)[int(j)] for j, q in zip(n, np.diag(r)) if abs(q) > 1.0e-8]
            )
        self.rows = z.rows(f.li, f.lr, self.use)
        self.nm = []
        self.at = {}
        for t in (0, 1):
            specs = [(l, r, y) for u, l, r, y in self.rows if u == t]
            n, m = np.array([p[:2] for p in specs], int).T
            self.nm.append((n, m))
            for g in z.labels:
                self.at[t, g] = np.array([A[z.index(t, n, m), y, g] for n, m, y in specs])

    def raw(self, k, g, u, kind="long"):
        z = self.z
        v = sum(
            w * self.one(p, q, np.atleast_1d(u) + shift) for p, q, shift, w in z.short(k, g, kind)
        )
        if kind == "vac":
            for row in self.currents:
                if row["n"]:
                    v += row["n"] * self.raw(
                        row["j"], row["g"], np.atleast_1d(u) + row["j"] / z.den, "short"
                    )
        return v

    def one(self, k, g, u):
        z = self.z
        j = k / z.den
        parts = []
        for t, (n, m) in enumerate(self.nm):
            b = np.pi * (2 if t == 0 else 3**0.5)
            x = lag(b * (u + j), max(n))
            y = lag(b * (u - j), max(n)) if k else x
            v = self.at[t, g][:, None] * (x[n] * y[m])
            if k:
                v += z.reflect(t, g) * self.at[t, z.parity[g]][:, None] * (x[m] * y[n])
            if t:
                v *= z.sign(k, g)
            parts.append(v.T)
        mu = np.asarray(self.heat)
        vals = self.multipliers[g] * np.exp(-np.outer(u, mu))
        if g == 1:
            vals -= 2 * self.dual * np.pi / mu * np.exp(-np.outer(u, 4 * np.pi * np.pi / mu))
        parts.append(vals * (2 if k else 1))
        return np.hstack(parts)
