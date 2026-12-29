"""Numerical controls built from exact character expansions.

These tests truncate known spectra. Small residuals test physics conventions.
They do not give rigorous error estimates for the omitted characters.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt
from unittest import TestCase

from flint import arb as A
from flint import ctx

from iterative_modular_bootstrap import xline, zfive, zpair, ztwo
from iterative_modular_bootstrap.accurate import lag
from iterative_modular_bootstrap.alternative import assemble
from iterative_modular_bootstrap.common import pieces, specs
from iterative_modular_bootstrap.proof import Proof, a


@lru_cache(None)
def chars(H):
    # Use units of 1/16. NS even and odd, and the Ramond ground character.
    ns = Counter({0: 1})
    r = Counter({1: 1})
    for k in range(8, H + 1, 16):
        ns.update({i + k: n for i, n in ns.items() if i + k <= H})
    for k in range(16, H + 1, 16):
        r.update({i + k: n for i, n in r.items() if i + k <= H})
    x, y = [Counter({i: n for i, n in ns.items() if i % 16 == t}) for t in (0, 8)]
    return x, y, r


@lru_cache(None)
def block(labels, H):
    x = Counter({0: 1})
    for k in labels:
        v = Counter()
        for j, n in chars(H)[k].items():
            v.update({i + j: m * n for i, m in x.items() if i + j <= H})
        x = v
    for k in range(16, H + 1, 16):
        x.subtract({i + k: n for i, n in x.items() if i + k <= H})
    x[16] += x[0]
    assert min(x.values()) >= 0
    return +x


def ising(family, cut):
    """Three Ising models. Spin flip on zero, one or two copies."""
    entries = Counter()
    H = 16 * cut
    n = {None: 0, ztwo: 1, zpair: 2}[family]
    for twisted in range(2 if n else 1):
        source = [(2, 2, 0), (1, 0, 1), (0, 1, 1)] if twisted else [(0, 0, 0), (1, 1, 0), (2, 2, 1)]
        for active in product(source, repeat=n):
            charge = sum(t for _, _, t in active) % 2
            g = ((3, 2) if twisted else (1, -1))[charge]
            if family is ztwo and g == 3:
                continue  # O and T identified
            for rest in product(range(3), repeat=3 - n):
                left, right = [
                    block(tuple(sorted([t[i] for t in active] + list(rest))), H) for i in (0, 1)
                ]
                for u, v in product(left, right):
                    if u + v < H:
                        entries[g, u, v] += left[u] * right[v]
    return rows(entries, 16, family)


def rows(entries, units, family):
    spectrum = []
    for (g, u, v), n in entries.items():
        assert entries[family.parity[g] if family else g, v, u] == n
        if u < v:
            continue
        j = Q(u - v, units) * (family.den if family else 1)
        assert j.denominator == 1 and (not family or family.channel(int(j), g))
        kind = "vac" if not u else "short" if not v else "long"
        spectrum.append((int(j), g, Q(u + v, units), kind, n))
    return spectrum


@lru_cache(None)
def affine(k, ell, cut):
    """Specialized Weyl character formula with Virasoro oscillators removed."""
    h = ell * (ell + 2)
    coeff = Counter()
    for w in range(-cut, cut + 1):
        offset = (k + 2) * w * w + (ell + 1) * w
        if offset <= cut:
            coeff[offset] += ell + 1 + 2 * (k + 2) * w
    for r in range(1, cut + 1):
        for _ in range(2):
            for i in range(r, cut + 1):
                coeff[i] += coeff[i - r]
    if ell == 0:
        coeff[1] += 1
    assert min(coeff.values()) >= 0
    return {h + 4 * (k + 2) * r: n for r, n in coeff.items() if n}


def wzw(k, cut):
    entries = Counter()
    units = 4 * (k + 2)
    pairs = (
        [(1, l, l) for l in range(k + 1)]
        if k == 2
        else [
            (g, l, r)
            for g, (i, j) in xline.labels.items()
            for l, r in ((2 * i, 2 * j), (7 - 2 * i, 7 - 2 * j))
        ]
    )
    for g, l, r in pairs:
        for (u, m), (v, n) in product(affine(k, l, cut).items(), affine(k, r, cut).items()):
            if u + v < units * cut:
                entries[g, u, v] += n * m
    return rows(entries, units, None if k == 2 else xline)


def shift_orbifold(cut):
    """A self-dual order-five shift of a compact boson, times a spectator Ising.

    Let momentum n and five times winding w run in prescribed residue
    classes. Exchanging n,w realizes the assumed self-gauging. The boson
    oscillators cancel eta. Add back the missing vacuum descendant.
    """
    H = 80 * cut

    @lru_cache(None)
    def chiral(t, i):
        ground = 4 * t * t
        terms = Counter(
            {ground + 5 * l: n for l, n in chars(cut * 16)[i].items() if ground + 5 * l < H}
        )
        if not ground and i == 0:
            terms[80] += 1
        return terms

    table = Counter()
    limit = isqrt(10 * cut)
    for g, (r, s) in zfive.labels.items():
        for w, n in product(range(-limit, limit + 1), repeat=2):
            if w % 5 != r % 5 or n % 5 != s % 5:
                continue
            for i in range(3):
                for (u, m), (v, l) in product(chiral(n + w, i).items(), chiral(n - w, i).items()):
                    if u + v < H:
                        table[g, u, v] += m * l
    return rows(table, 80, zfive)


def residuals(family, seq, v, cut):
    """Sum every order-3 row directly. Also check one mixed polynomial."""
    L = 3
    channels = list(family.labels) if family else [1]
    columns = [channels for _ in range(5)]
    basis = family.rows(L, L, columns) if family else [(*t, 1) for t in specs(L, L, False)]
    cos = lambda x: (A.pi() * a(x)).cos()
    mat = family.matrix(cos) if family else {}
    mult, dual = (
        family.thermal(cos)
        if family is xline
        else (family.mult, family.den)
        if family
        else ({1: 1}, 1)
    )
    den = family.den if family else 1

    @lru_cache(None)
    def vector(t, x):
        return lag(A.pi() * (2 if not t else A(3).sqrt()) * a(x), L)

    heat = [3.5, 4.25]
    terms = sorted({(t, l, r) for t, l, r, g in basis})
    direct = Counter()
    thermal = [A(0) for _ in heat]
    for k, g, D, kind, n in seq:
        for kk, gg, add, mu in (family.short if family else pieces)(k, g, kind):
            u = D + add + v
            j = Q(kk, den)
            for t, l, r in terms:
                h, hb = vector(t, u + j), vector(t, u - j)
                sig = n * mu * ((family.sign(kk, gg) if family else (-1) ** kk) if t else 1)
                direct[t, l, r, gg] += sig * h[l] * hb[r]
                if kk:
                    other = family.parity[gg] if family else gg
                    direct[t, l, r, other] += (
                        sig * (family.reflect(t, gg) if family else 1) * h[r] * hb[l]
                    )
            for i, b in enumerate(heat):
                value = mult[gg] * (-a(u) * b).exp()
                if gg == 1:
                    value -= dual * 2 * A.pi() / b * (-4 * A.pi() ** 2 * a(u) / b).exp()
                thermal[i] += (2 if kk else 1) * n * mu * value
    vals = []
    for t, l, r, y in basis:
        if family:
            vals.append(
                sum(mat[family.index(t, l, r), y, g] * direct[t, l, r, g] for g in channels)
            )
        else:
            vals.append(direct[t, l, r, 1])
    vals.extend(thermal)
    weights = [(((j * 19 + 41) % 151) - 75) / 64 for j in range(len(basis))] + [1.0, -0.75]
    st = dict(cut=".01", gauge=False, base={}, known=[dict(j=0, g=1, n=1, lo=str(v), hi=str(v))])
    cand = dict(
        kind="count", key=[0, 1], border=str(cut), sgn=1, orders=[L, L], heat=heat, weights=weights
    )
    if family:
        cand["use"] = columns
        st["family"] = {xline: "so37", ztwo: "z2", zpair: "zpair", zfive: "pf5"}[family]
        if family is zpair:
            st["cuts"] = {"1": ".01", "-1": "0", "2": "0", "3": "0"}
    proof = Proof(st, cand, 384)
    assemble(proof)
    mixed = sum(n * proof.local(k, g, v + D, Q(0), kind, order=1)[0] for k, g, D, kind, n in seq)
    assert (mixed - sum(a(w) * val for w, val in zip(weights, vals, strict=True))).contains(0)
    return len(vals), max(abs(p).upper() for p in vals + [mixed])


class KnownModels(TestCase):
    def check(self, family, seq, v, cut):
        save = ctx.prec
        try:
            ctx.prec = 384
            size, residual = residuals(family, seq, v, cut)
            print(
                "Truncated character control",
                family.__name__ if family else "ordinary",
                len(seq),
                "groups",
                size,
                "rows",
                float(residual),
            )
            self.assertLess(residual, 1.0e-18)
        finally:
            ctx.prec = save

    def test_ising_cubed(self):
        for family in (None, ztwo, zpair):
            with self.subTest(kernel=family):
                seq = ising(family, 23)
                if family is ztwo:
                    self.assertIn((1, 2, Q(1, 2), "short", 1), seq)
                if family is zpair:
                    self.assertIn((2, 3, Q(1), "short", 1), seq)
                    self.assertIn((0, 3, Q(1, 4), "long", 1), seq)
                self.check(family, seq, Q(-1, 24), 23)

    def test_three_chiral_currents(self):
        seq = wzw(2, 23)
        self.assertIn((1, 1, Q(1), "short", 3), seq)
        self.check(None, seq, Q(-1, 24), 23)

    def test_unitary_line_system(self):
        seq = wzw(7, 34)
        self.assertIn((9, 1, Q(1), "short", 3), seq)
        self.assertIn((2, xline.by_pair[1, 0], Q(2, 9), "short", 3), seq)
        self.check(xline, seq, Q(-1, 9), 34)

    def test_order_five(self):
        self.check(zfive, shift_orbifold(27), Q(-1, 24), 27)

    def test_wzw_search(self):
        """Ensure that every recovered mandatory rank still contains its exact level."""
        from pathlib import Path
        from tempfile import TemporaryDirectory

        from iterative_modular_bootstrap import run
        from iterative_modular_bootstrap.common import floor, read

        seq = wzw(2, 10)
        expected = {
            j: sorted(d for k, g, d, t, n in seq if k == j and t != "vac" for _ in range(n))
            for j in range(3)
        }
        plan = Path(__file__).parent / "fixtures/wzw.json"
        with TemporaryDirectory() as tmp:
            root = Path(tmp) / "results"
            rows = run(plan, root)
            self.assertTrue(rows[-1]["bulk_slots"] > 0)
            for row in rows[1:]:
                self.assertTrue(Q(row["c_min"]) <= Q(3, 2) <= Q(row["c_max"]))
                s = read(root / f"{row['round']:02d}" / "new.json")
                counts = Counter()
                for r in s["known"][1:]:
                    j = r["j"]
                    d = expected[j][counts[j]]
                    self.assertTrue(Q(r["lo"]) <= d - Q(1, 24) <= Q(r["hi"]))
                    counts[j] += 1
                for j in expected:
                    self.assertLessEqual(floor(s, j, 1), expected[j][counts[j]] - Q(1, 24))
