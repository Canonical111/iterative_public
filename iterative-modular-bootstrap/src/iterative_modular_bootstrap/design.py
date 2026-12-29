"""Proposal engine. Floating point LP decisions are never used as evidence."""

import math
import warnings
from fractions import Fraction as Q

import numpy as np
from scipy import linalg, optimize, special

from .common import echo, floor, has_cur, pieces, sectors, specs, spin, symmetry, vac

warnings.filterwarnings("ignore", category=optimize.OptimizeWarning)
pi = np.pi


def lag(x, L):
    v = np.empty((L + 1, len(x)), dtype=x.dtype)
    v[0] = np.exp(-x / 2)
    if L:
        v[1] = (0.5 - x) * v[0]
    for k in range(1, L):
        v[k + 1] = ((2 * k + 0.5 - x) * v[k] - (k - 0.5) * v[k - 1]) / (k + 1)
    return v


def modes(rr, heat, j, g, u):
    u = np.asarray(u)
    out = []
    for t in (0, 1):
        nm = [r[1:] for r in rr if r[0] == t]
        if not nm:
            continue
        n, m = np.asarray(nm).T
        b = pi * (3**0.5 if t else 2)
        v = lag(b * (u + j), max(n))
        u2 = lag(b * (u - j), max(n)) if j else v
        f = v[n] * u2[m]
        if j:
            f += v[m] * u2[n]
        if t:
            if j % 2:
                f = -f
            if g < 0:
                f[(n - m) % 3 == 0] *= -2
        out.append(f.T)
    if heat:
        b = np.asarray(heat)
        vals = np.exp(-np.outer(u, b)) - 2 * pi / b * np.exp(-np.outer(u, 4 * pi * pi / b))
        out.append(vals * (2 if j else 1))
    return np.hstack(out)


def sing(rows, heat):
    # A single smooth positive thermal comparison for unknown u>1.
    return len(rows) + len(heat)


def ev(rows, heat, j, g, kind, u):
    u = np.atleast_1d(u)
    return sum(k * modes(rows, heat, h, b, u + shift) for h, b, shift, k in pieces(j, g, kind))


def fac(j):
    return 2 if j else 1


def h(eta, j, u, sh=False):
    x = np.exp(-eta * u) * (2 if j else 1)
    return x * (1 - np.exp(-eta) if sh else 1)


class Search:
    def __init__(self, st, cfg):
        self.basis = None
        self.basis_status = "not prepared"
        self.basis_error = ""
        self.st = st
        self.cfg = cfg
        self.li = cfg.get("li", 23)
        self.lr = cfg.get("lr", 15)
        self.L = L = max(self.li, self.lr)
        self.eta = cfg.get("eta", 0.255)
        self.heat = cfg.get("heat", [0.255, 0.45, 0.8, 1.25, 1.95, 2.9, 4.5])
        assert self.heat[0] == self.eta
        self.group = symmetry(st)
        self.pf = self.group is not None
        self.charged = st["gauge"] or st.get("family") == "z2"
        if self.pf:
            from .zdesign import Kernel

            self.kernel = Kernel(self)
            self.rr = rr = self.kernel.rows
        else:
            self.rr = rr = specs(self.li, self.lr, st["gauge"])
        et = self.eta

        def raw(j, g, u, kind="long"):
            return ev(rr, self.heat, j, g, kind, u)

        if self.pf:
            raw = self.kernel.raw
        self.raw = raw
        W = []
        self.blocks = []
        self.small = []
        order = cfg.get("nlo", 7)
        x = self.cx = -np.cos(np.linspace(0, pi, order))
        if cfg.get("accurate"):
            from .accurate import known

            self.mean, self.small = known(st, rr, self.heat, x, cfg.get("proposal_bits", 140))
        else:
            for k, r in enumerate(st["known"]):
                lo, hi = [Q(r[p]) for p in ["lo", "hi"]]
                points = np.array(
                    [
                        np.longdouble(str(z.numerator)) / np.longdouble(str(z.denominator))
                        for z in [(lo + hi) / 2, (hi - lo) / 2]
                    ]
                )
                arr = raw(
                    r["j"],
                    r["g"],
                    points[0] + points[1] * x.astype(np.longdouble),
                    "vac" if k == 0 else "long",
                )
                val = raw(r["j"], r["g"], points[:1], "vac" if k == 0 else "long")[0]
                W.append(val * r["n"])
                dif = np.asarray((arr - val) * r["n"], float)
                self.small.append(dif)
                self.blocks.append((k, r, points, arr))
            self.mean = -np.asarray(sum(W), float)
        start = int(cfg.get("J", math.ceil(0.44 * L + 7)))
        if self.pf:
            self.keys = self.group.keys(self.group.den * start)
        else:
            self.keys = [(j, g) for j in range(start + 1) for g in sectors(st)]
        self.a = {}
        self.NG = NG = cfg.get("ng", L + 6)
        zs = special.roots_laguerre(NG)[0] / (2 * (pi * 3**0.5 - et))
        self.gauss = np.r_[0.0, zs]
        peak = []
        for key in self.keys:
            j, g = key
            lo = float(floor(st, j, g))
            self.a[key] = lo
            u = lo + self.gauss
            ar = raw(j, g, u) / h(et, j, u)[:, None]
            peak.append(ar)
        nref = len(self.gauss)
        self.nref = nref
        self.P = np.vstack(peak)
        s = np.max(abs(self.P), axis=0)
        s = np.maximum(s, np.max(abs(np.vstack(self.small)), axis=0))
        if cfg.get("min_scale"):
            s = np.maximum(s, float(cfg["min_scale"]))
        assert np.min(s) > 0
        A = np.vstack([self.P, *self.small]) / s
        left, sigma, vt = linalg.svd(A, full_matrices=False, check_finite=False)
        reg = cfg.get("reg", 1.0e-7)
        ok = sigma > reg
        self.U = (vt[ok] / sigma[ok, None] / s).T
        self.W = left[: len(self.P), ok]
        self.dim = self.U.shape[1]
        self.diffs = np.stack(self.small) @ self.U
        self.low = self.mean @ self.U
        if cfg.get("known_polish"):
            # Over each *known* band, use the Chebyshev interpolant to find
            # new candidate rows. Rounded differences from assembling the
            # search system never enter the continuum proof.
            self.narrow = np.array(
                [
                    Q(r["hi"]) - Q(r["lo"]) <= Q(str(cfg.get("polish_span", 0.08)))
                    for r in st["known"]
                ]
            )
            self.vand = np.linalg.inv(np.polynomial.chebyshev.chebvander(x, order - 1))
        if cfg.get("inspect"):
            idx = np.argsort(abs(self.low))[-4:]
            echo(
                "conditioning",
                np.min(s),
                "scaled mean",
                np.linalg.norm(self.mean / s),
                "dominant modes",
                [
                    (
                        round(float(self.low[k]), 5),
                        float(sigma[ok][k]),
                        int(np.argmax(abs(self.U[:, k]))),
                    )
                    for k in idx
                ],
            )
        if cfg.get("thermal"):
            # Projection in the sampled metric avoids solving against the
            # near-singular inverse of the preconditioning transform.
            self.aux = [
                left[:, ok].T
                @ np.vstack(
                    [self.P[:, -len(self.heat) :], *[d[:, -len(self.heat) :] for d in self.small]]
                )
            ]
        else:
            self.aux = [linalg.lstsq(self.U, np.eye(self.U.shape[0])[:, -len(self.heat) :])[0]]
        if cfg.get("global_orders"):
            # Global low-order derivative subspace, retained alongside the
            # directions selected for this spin. Like the thermal generators,
            # these auxiliary directions are projected in the sampled norm.
            ii = [i for i, row in enumerate(rr) if row[1] + row[2] <= cfg["global_orders"][row[0]]]
            W = np.vstack([self.P[:, ii], *[d[:, ii] for d in self.small]])
            self.aux.append((left[:, ok].T @ W) / s[ii])
        keep = self.cfg.get("carry", 0)
        if keep:
            _, _, V = linalg.svd(self.diffs.reshape(-1, self.dim), full_matrices=False)
            self.aux.append(V[:keep].T)
        # Laguerre grid is used only for preconditioning. Enforce the constraints
        # on a separate dense grid with local refinements.
        self.rawgrid()
        echo(
            "precondition",
            len(rr),
            self.dim,
            "condition",
            round(np.log10(sigma[0] / sigma[ok][-1]), 2),
            "norm",
            round(np.linalg.norm(self.low), 3),
            "grid",
            len(self.G),
        )

    def rawgrid(self):
        L = self.L
        st = self.st
        eta = self.eta
        self.z = np.arange(0, np.sqrt(L * 0.46 + 8), self.cfg.get("dz", 0.108) / np.sqrt(L)) ** 2
        self.bases = {}
        self.shorts = {}
        self.current_points = {}
        ii = 0
        # At large cutoff the two copies of the raw matrix can be the
        # largest allocation in the search. Process one spin at a time.
        expected = len(self.keys) * len(self.z) + self.cfg.get("short_nodes", 1) * sum(
            has_cur(st, *k) for k in self.keys
        )
        self.G = np.empty((expected, self.U.shape[1]))
        if self.cfg.get("thermal"):
            self.hG = np.empty((expected, len(self.heat)))

        def keep(start, rows):
            part = slice(start, start + len(rows))
            self.G[part] = rows @ self.U
            if self.cfg.get("thermal"):
                self.hG[part] = rows[:, -len(self.heat) :]

        for key in self.keys:
            j, g = key
            self.bases[key] = ii
            grid = self.z + self.a[key]
            keep(ii, self.raw(j, g, grid) / h(eta, j, grid)[:, None])
            ii += len(grid)
        for key in self.keys:
            j, g = key
            if has_cur(st, j, g):
                k = self.cfg.get("short_nodes", 1)
                vs = vac(st)
                v = float(spin(st, j)) + sum(map(float, vs)) / 2
                if k == 1:
                    self.shorts[key] = ii
                    ii += 1
                    self.current_points[key] = v
                    keep(ii - 1, self.raw(j, g, [v], "short") / h(eta, j, v, True))
                else:
                    self.shorts[key] = np.arange(ii, ii + k)
                    ii += k
                    u = v + float(vs[1] - vs[0]) * 0.5 * np.cos(np.linspace(0, pi, k))
                    self.current_points[key] = u
                    keep(ii - k, self.raw(j, g, u, "short") / h(eta, j, u, True)[:, None])
        self.ngrid = len(self.z)
        self.nall = len(self.z) * len(self.keys)
        assert ii == expected

    def focus(self, key, move=None):
        i = self.keys.index(key) * self.nref
        z = self.W[i : i + self.nref]
        if self.cfg.get("full"):
            T = np.eye(self.dim)
        else:
            # Directions concentrated on the selected spin, and on the low-band uncertainties.
            P = [z]
            for delta in self.cfg.get("neighbor_spins", []):
                for sigma in self.group.labels if self.pf else sectors(self.st):
                    nxt = (key[0] + delta, sigma)
                    if nxt in self.bases:
                        b = self.keys.index(nxt) * self.nref
                        P.append(self.W[b : b + self.nref])
            if self.st["gauge"] and self.cfg.get("pair"):
                a = self.keys.index((key[0], -key[1])) * self.nref
                P.append(self.W[a : a + self.nref])
            if self.pf and self.cfg.get("pair"):
                for k, zeta in self.keys:
                    if k != key[0] or zeta == key[1]:
                        continue
                    b = self.keys.index((k, zeta)) * self.nref
                    P.append(self.W[b : b + self.nref])
            if self.pf and self.cfg.get("with_null") and key in self.shorts:
                k, zeta = key
                d = self.group.den
                v = (abs(k - d), zeta if k >= d else self.group.parity[zeta])
                b = self.keys.index(v) * self.nref
                P.append(self.W[b : b + self.nref])
            if move is not None:
                loc = self.diffs[move]
                for b in range(1, 4):
                    v = (self.cx**b) @ loc
                    P.append(v[None, :] / max(np.linalg.norm(v), 1.0e-40))
            _, d, V = linalg.svd(np.vstack(P), full_matrices=False)
            T = V[d > self.cfg.get("filter", 0.15)].T
            # Retain the thermal generators exactly, and selected nuisance directions if requested.
            span = [T, *self.aux]
            if move is not None:
                span.append(self.diffs[move].T)
            space = np.column_stack(span)
            if self.cfg.get("remove_slow"):
                # Duplicate near-parallel rays make a relaxed LP degenerate.
                # One exact thermal generator is appended below.
                pos = self.aux[0][:, 0]
                pos = pos / linalg.norm(pos)
                space -= np.outer(pos, pos @ space)
            try:
                T = linalg.orth(space, rcond=1e-10)
            except linalg.LinAlgError:
                # QR iteration fallback if divide and conquer fails on
                # columns whose numerical ranks almost coincide.
                u, d, _ = linalg.svd(space, full_matrices=False, lapack_driver="gesvd")
                T = u[:, d > d[0] * 1.0e-10]
        self.T = T
        self.tr = self.U @ T
        self.c = self.low @ T
        self.D = self.diffs @ T
        self.F = self.G @ T
        self.key = key
        self.count_basis = {}
        self.cidx = self.shorts.get(key)
        self.glob0 = self.bases[key]
        self.loc = self.a[key]
        if self.cfg.get("thermal"):
            # Include the slow atom exactly for a strictly positive feasible
            # direction, even if SVD has suppressed it in the reduced span.
            i = -len(self.heat)
            col = np.zeros(self.tr.shape[0])
            col[i] = 1.0
            self.tr = np.column_stack((self.tr, col))
            self.c = np.r_[self.c, self.mean[i]]
            self.D = np.concatenate([self.D, np.stack(self.small)[:, :, i, None]], axis=2)
            self.F = np.column_stack((self.F, self.hG[:, 0]))
        if self.st.get("deltas"):
            from .correlated import add_columns

            add_columns(self)
        self.dir = self.tr.shape[1]
        self.initial = np.unique(
            np.r_[
                np.arange(self.nall, len(self.F)),
                np.arange(0, self.nall, self.ngrid),
                np.arange(self.glob0, self.glob0 + len(self.z), 5),
                np.arange(0, self.nall, 197),
            ]
        )

    def refine_minima(self, x, rhs, tau, sgn, both, iscount):
        """Propose LP cuts near minima of the smooth parts of each row.

        A three-point interpolant on the nonuniform grid selects coordinates
        only. Every added cut is re-evaluated there. Ignoring a dip can only
        cause a failed candidate, since the later Arb test covers all cells.
        """
        z = self.z
        v = (self.F[: self.nall] @ x - rhs[: self.nall]).reshape(-1, len(z))
        if iscount:
            for k in [self.key, (self.key[0], -self.key[1])] if both else [self.key]:
                q = self.keys.index(k)
                # Discontinuities at the count edge are handled by the
                # dense local grid and the dedicated endpoint inequality.
                ix = np.searchsorted(z, tau)
                if ix < len(z):
                    v[q, max(0, ix - 1) : ix + 1] = np.nan
        slopes = np.diff(v, axis=1) / np.diff(z)
        a = np.diff(slopes, axis=1) / (z[2:] - z[:-2])
        b = slopes[:, 1:] - a * np.diff(z)[1:]
        with np.errstate(divide="ignore", invalid="ignore"):
            step = -0.5 * b / a
            hmin = v[:, 1:-1] + 0.5 * b * step
            ix, cols = np.where(
                (a > 0) & (hmin < -2.0e-8) & (step > -np.diff(z)[:-1]) & (step < np.diff(z)[1:])
            )
        if not len(ix):
            return None
        rows = []
        targets = []
        for i in np.unique(ix):
            k = self.keys[i]
            j, g = k
            ci = cols[ix == i]
            trial = z[ci + 1] + step[i, ci]
            u = self.a[k] + trial
            norm = h(self.eta, j, u)
            cand = (self.raw(j, g, u) @ self.tr) / norm[:, None]
            y = np.full(len(ci), self.cfg.get("margin", 0.00002), dtype=float)
            if iscount and (k == self.key or both and j == self.key[0]):
                y += sgn * (trial <= tau if sgn > 0 else trial < tau) / norm
            ok = cand @ x < y - 1.0e-7
            if np.any(ok):
                rows.append(cand[ok])
                targets.append(y[ok])
        if not rows:
            return None
        return np.vstack(rows), np.concatenate(targets)

    def polish_known(self, x, lb, warm):
        """Restore the epigraph inequalities at interior minima of narrow bands."""
        # Most rows are monotone. Find interior extrema only when the
        # derivative of the interpolant may change sign on [-1, 1].
        v = self.D @ x - lb
        c = v @ self.vand.T
        dc = np.polynomial.chebyshev.chebder(c, axis=1)
        check = self.narrow & (np.abs(dc[:, 0]) + 1.0e-9 < np.sum(np.abs(dc[:, 1:]), axis=1))
        if not np.any(check):
            return False
        # The existing slack includes previously inserted cuts.
        slack = np.asarray(warm.h.getSolution().col_value[self.dir :])
        rows = []
        rhs = []
        for k in np.flatnonzero(check):
            y = np.polynomial.chebyshev.chebroots(dc[k])
            y = y[(abs(y.imag) < 1.0e-9) & (abs(y.real) < 1.0)].real
            if not len(y):
                continue
            interp = np.polynomial.chebyshev.chebvander(y, len(self.cx) - 1) @ self.vand
            miss = (interp @ v[k]) + slack[k]
            for arg, f in zip(y[miss < -1.0e-7], interp[miss < -1.0e-7]):
                if hasattr(self, "trace_low"):
                    self.trace_low.append((int(k), float(arg)))
                u = np.zeros(self.dir + len(lb))
                u[: self.dir] = f @ self.D[k]
                u[self.dir + k] = 1.0
                rows.append(u)
                rhs.append(float(f @ lb[k]))
        if rows:
            warm.rows(np.asarray(rows), np.asarray(rhs))
        return bool(rows)

    def grid_minima(self, error, take):
        """Most negative untested local minima on the full unknown grid."""
        error[take] = 1.0e9
        r = error[: self.nall].reshape(-1, self.ngrid)
        hit = np.flatnonzero(
            (r <= np.roll(r, 1, axis=1)) & (r <= np.roll(r, -1, axis=1)) & (r < -1.0e-7)
        )
        return hit[np.argsort(error[hit])[: max(self.dir, 30)]]

    def prepare_basis(self):
        """Build a seed in the parent, before the workers fork."""
        cfg = self.cfg
        self.basis = None
        self.basis_error = ""
        self.basis_status = next(
            (
                reason
                for skipped, reason in (
                    (not cfg.get("reuse_basis", True), "disabled"),
                    (not cfg.get("warm"), "warm=false"),
                    (not cfg.get("full"), "full=false"),
                    (self.pf or self.st["gauge"], "line or gauge system"),
                )
                if skipped
            ),
            "ready",
        )
        if self.basis_status != "ready":
            echo("Skipping shared basis", self.basis_status)
            return
        from .simplex import seed_grid

        self.focus((0, 1), move=0)
        try:
            self.basis = seed_grid(self)
        except (ArithmeticError, RuntimeError, linalg.LinAlgError) as exc:
            self.basis_status = "failed"
            self.basis_error = str(exc) or type(exc).__name__
            echo("Using cold LP starts", self.basis_error)
            return
        echo("Shared basis rows", len(self.basis.known), "known", len(self.basis.grid), "grid")

    def run(self, tau, sgn, move=None, moment=None, current=False, both=False, **params):
        args = (tau, sgn, move, moment, current, both)
        start = "cold" if self.cfg.get("warm") else "scipy"
        reason = ""
        first = {}
        if self.basis is not None:
            carried = move is None and not current and not both and sgn in self.count_basis
            start = "count" if carried else "neutral"
            try:
                first = self._solve(*args, self.basis)
                if first.get("converged"):
                    first["start"] = start
                    return first
                reason = first.get("err", "cut limit")
            except (ArithmeticError, RuntimeError, linalg.LinAlgError) as exc:
                reason = str(exc) or type(exc).__name__
            self.count_basis.pop(sgn, None)
            echo("Retrying LP without shared basis", self.key, tau, sgn, reason)
        sol = self._solve(*args, None)
        sol["start"] = start
        if reason:
            sol["retry_reason"] = reason
            sol["basis_changes"] = first.get("basis_changes", "")
            sol["retry_pivots"] = sol.get("first_pivots", "")
            sol["first_pivots"] = first.get("first_pivots", "")
        return sol

    def _solve(self, tau, sgn, move, moment, current, both, seed):
        # Bound cumulative count at [first legal energy, first + tau].
        # sgn = +1 majorant, -1 minorant, so objective <2, <0 implies count=1.
        st = self.st
        cfg = self.cfg
        keep_count = seed is not None and move is None and not current and not both
        if keep_count:
            seed = self.count_basis.get(sgn, seed)
        j, g = self.key
        lo = self.loc
        N, D = self.D.shape[0], self.dir
        scale = cfg.get("box", 150.0)
        margin = float(cfg.get("margin", 0.00002))
        rhs = np.full(len(self.F), margin)
        sel = (
            (self.z <= tau if sgn > 0 else self.z < tau)
            if move is None and not current
            else np.zeros(len(self.z), bool)
        )
        loc = self.glob0 + np.flatnonzero(sel)
        rhs[loc] += sgn / h(self.eta, j, lo + self.z[sel])
        if self.cidx is not None and move is None:
            rhs[self.cidx] += sgn / h(self.eta, j, self.current_points[self.key], True)
        if both:
            assert self.charged and g == 1 and move is None and not current
            assert self.a[j, -g] == lo
            other = self.bases[j, -g] + np.flatnonzero(sel)
            rhs[other] += sgn / h(self.eta, j, lo + self.z[sel])
            loc = np.r_[loc, other]
            if (j, -g) in self.shorts:
                rhs[self.shorts[j, -g]] += sgn / h(self.eta, j, self.current_points[j, -g], True)
        dzlocal = cfg.get("dzlocal", 0.017)
        upper = min(max(tau + 0.7, cfg.get("local_range", 0)), self.z[-1])
        u = np.r_[tau, np.arange(0, math.sqrt(upper), dzlocal / self.L**0.5) ** 2]
        # An active local cut belongs to its original offset, not an index
        # on a moving grid. Recompute its RHS using the new count border.
        if keep_count and seed.local:
            u = np.r_[u, seed.local]
        u = np.unique(u)
        weight = h(self.eta, j, u + lo)
        locarr = self.raw(j, g, u + lo) @ self.tr / weight[:, None]
        sel = u <= tau if sgn > 0 else u < tau
        if move is not None or current:
            sel[:] = False
        locrhs = margin + sgn * sel / weight
        active = u == tau
        if keep_count and seed.local:
            active[np.searchsorted(u, seed.local)] = True
        if cfg.get("dense_pair") and self.charged and abs(g) == 1 and move is None:
            x = self.a[j, -g]
            w = h(self.eta, j, x + u)
            alt = self.raw(j, -g, x + u) @ self.tr / w[:, None]
            locarr = np.vstack((locarr, alt))
            locrhs = np.r_[locrhs, margin + sgn * sel / w if both else np.full(len(w), margin)]
            active = np.tile(active, 2)
        if self.pf and self.cfg.get("dense_short") and current:
            # A short current subtracts a long representation in a
            # neighboring spin sector. A coarse grid can put a spurious
            # narrow dip under that subtraction or under its first peak.
            arrays = [locarr]
            d = self.group.den
            for m, r in [(j, g), (abs(j - d), g if j >= d else self.group.parity[g])]:
                u0 = self.a[m, r]
                zz = (
                    np.arange(0, math.sqrt(7), float(self.cfg["dense_short"]) / math.sqrt(self.L))
                    ** 2
                )
                z = u0 + zz
                arrays.append(self.raw(m, r, z) @ self.tr / h(self.eta, m, z)[:, None])
            locarr = np.vstack(arrays)
            locrhs = np.full(len(locarr), margin)
            active = np.zeros(len(locarr), bool)
        take = np.zeros(len(self.F), bool)
        take[self.initial] = True
        take[loc] = True
        m = len(self.D[0])
        epigraph = np.eye(N).repeat(m, axis=0)
        low = np.column_stack((self.D.reshape(-1, D), epigraph))
        lb = np.zeros((N, m))
        shift = 0.0
        if moment:
            from .moments import relative

            idx, power = moment
            for ix in idx:
                a, b = relative(st, idx, ix)
                term = sgn * 0.5 * (float(a) + float(b) * self.cx) ** power
                v = sgn * 0.5 * float(a) ** power
                lb[ix] = term - v
                shift += v
        elif move is not None:
            lb[move] = sgn * self.cx
        obj = np.r_[self.c, np.ones(N)]
        bnd = [(-scale, scale)] * D + [(0.0, None)] * N
        if cfg.get("warm"):
            from .simplex import Warm, add_missing_bands

            if seed is None:
                warm = Warm(obj, D, scale, low, lb.ravel(), cfg)
            else:
                # Begin with the band endpoints and every nonbasic row of
                # the seed. Interior nodes remain eligible on every solve.
                included = np.zeros_like(lb, dtype=bool)
                included[:, [0, -1]] = True
                included.flat[seed.known] = True
                low_ids = np.flatnonzero(included)
                take[seed.grid] = True
                labels = [("band", i) for i in low_ids]
                warm = Warm(obj, D, scale, low[low_ids], lb.ravel()[low_ids], cfg)
            added = np.zeros_like(take)
            extra = np.zeros_like(active)
        else:
            warm = None
        cache_error = ""
        passes = 0
        lowpasses = 0
        converged = False
        for nit in range(cfg.get("steps", 35)):
            q = np.flatnonzero(take)
            if warm:
                rows = take & (~added)
                local = active & (~extra)
                A = np.vstack([self.F[rows], locarr[local]])
                targets = np.r_[rhs[rows], locrhs[local]]
                if seed is not None:
                    labels.extend(("grid", i) for i in np.flatnonzero(rows))
                    labels.extend(("local", z) for z in u[local])
                if seed is not None and nit == 0:
                    warm.rows(A, targets)
                    seed.restore(warm, labels)
                    result = warm.solve([], [])
                else:
                    result = warm.solve(A, targets)
                if result is None:
                    return dict(
                        err=warm.status or "simplex did not return optimal",
                        nit=nit,
                        first_pivots=warm.start_pivots,
                        basis_changes=warm.basis_changes,
                        cache_error=cache_error,
                    )
                x, cost = result
                added |= take
                extra |= active
            else:
                A = np.vstack([self.F[q], locarr[active]])
                B = np.vstack((np.pad(A, ((0, 0), (0, N))), low))
                b = np.r_[rhs[q], locrhs[active], lb.ravel()]
                out = optimize.linprog(
                    obj,
                    A_ub=-B,
                    b_ub=-b,
                    bounds=bnd,
                    method="highs-ds",
                    options={
                        "threads": 1,
                        "parallel": False,
                        "primal_feasibility_tolerance": 1.0e-8,
                        "dual_feasibility_tolerance": 1.0e-8,
                        **({"maxiter": int(cfg["maxiter"])} if "maxiter" in cfg else {}),
                    },
                )
                if out.x is None or not out.success:
                    return dict(err=out.message, nit=nit)
                x = out.x[:D]
                cost = out.fun
            hit = self.grid_minima(self.F @ x - rhs, take)
            e = locarr @ x - locrhs
            e[active] = 1.0e9
            z = np.flatnonzero(
                (e <= np.r_[1.0e9, e[:-1]]) & (e <= np.r_[e[1:], 1.0e9]) & (e < -1.0e-7)
            )
            more_known = seed is not None and add_missing_bands(
                warm, self.D, x, low, lb, included, labels
            )
            if not len(hit) and not len(z) and not more_known:
                if keep_count and not lowpasses and not passes:
                    from .simplex import SharedBasis

                    # Interpolation cuts added by either polishing step
                    # depend on the objective. Never carry them forward.
                    try:
                        self.count_basis[sgn] = SharedBasis(warm.h.getBasis(), labels)
                    except (ArithmeticError, RuntimeError) as exc:
                        self.count_basis.pop(sgn, None)
                        cache_error = str(exc) or type(exc).__name__
                if warm and lowpasses < cfg.get("known_polish", 0):
                    if self.polish_known(x, lb, warm):
                        lowpasses += 1
                        continue
                if warm and passes < cfg.get("polish", 0):
                    more = self.refine_minima(x, rhs, tau, sgn, both, move is None and not current)
                    if more is not None:
                        warm.rows(*more)
                        passes += 1
                        continue
                converged = True
                break
            take[hit] = True
            active[z] = True
        sol = dict(
            cost=cost + shift,
            first_pivots=warm.start_pivots if warm else "",
            basis_changes=warm.basis_changes if seed is not None else "",
            cache_error=cache_error,
            weights=(self.tr @ x).tolist(),
            nit=nit,
            converged=converged,
            scale=float(np.max(np.abs(x))),
            active=int(len(q)),
        )
        nlinks = len(self.link_scales) if st.get("deltas") else 0
        sol["basis_scale"] = float(np.max(np.abs(x[: D - nlinks]), initial=0.0))
        sol["link_scale"] = float(np.max(np.abs(x[D - nlinks :]), initial=0.0))
        if st.get("deltas"):
            sol["slopes"] = (x[-len(self.link_scales) :] / self.link_scales).tolist()
        return sol
