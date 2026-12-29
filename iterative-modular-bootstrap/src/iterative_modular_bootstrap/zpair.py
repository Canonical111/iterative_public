"""Four-sector modular equations for a parent CFT and its distinct Z2 gauging.

The tuple is (spatial twist, electric charge), and k = 2*abs(J).
The parent has E + O, the orbifold E + T. X is a defect sector only.
All four contributions are separate. There is no O = T identification.
"""

from fractions import Fraction as Q

from .common import cutoff, floor, has_cur, vac

den = 2
E, O, T, X = 1, -1, 3, 2
labels = {E: (0, 0), O: (0, 1), T: (1, 0), X: (1, 1)}
names = {E: "E", O: "O", T: "T", X: "X"}
parity = {g: g for g in labels}
mult = {g: 1 for g in labels}
m = {g: r * s for g, (r, s) in labels.items()}


def channel(k, g):
    return g in labels and (k - m[g]) % 2 == 0


def keys(last):
    return [(k, g) for k in range(last + 1) for g in labels if channel(k, g)]


def sign(k, g):
    assert channel(k, g)
    return (-1) ** ((k - m[g]) // 2)


def reflect(t, g):
    return -1 if t and g == X else 1


def index(t, l, r):
    return (l + r) % 2 if t == 0 else 2 + (l - r) % 3


def rows(li, lr, use):
    assert len(use) == 5 and all(all(g in labels for g in seq) for seq in use)
    return [
        (t, n - r, r, y)
        for t, L in enumerate([li, lr])
        for n in range(L + 1)
        for r in range(n // 2 + 1)
        for y in use[index(t, n - r, r)]
        if not (t and n == 2 * r and y == X)
    ]


def matrix(cos):
    # cos(x) denotes cos(pi*x). Transform of the four projected traces.
    S = {E: (1, 1, 1, 1), O: (1, 1, -1, -1), T: (1, -1, 1, -1), X: (1, -1, -1, 1)}

    def phase(h, y, g):
        return (-1) ** h if h < 2 else cos(Q(m[g] + m[y], 2) + Q(2 * (h - 2), 3))

    return {
        (h, y, g): int(g == y) - phase(h, y, g) * S[y][i] / 2
        for h in range(5)
        for y in labels
        for i, g in enumerate(labels)
    }


def short(k, g, which):
    assert channel(k, g)
    if which == "vac":
        assert k == 0 and g == E
        return [(0, E, 0, 1), (2, E, 1, -1), (0, E, 2, 1)]
    assert which in ("short", "long")
    if which == "long":
        return [(k, g, 0, 1)]
    assert k
    return [(k, g, 0, 1), (abs(k - 2), g, 1, -2 if k == 2 else -1)]


def make(c, dc, entries, cuts):
    """Use one scalar slot per (sector, dimension, radius) tuple.

    Inputs are decimal strings. A missing cut means no gap in that sector.
    All flux temperatures and the three physical-sector assumptions can be
    generated without opening the posterior reference or any fitted files.
    """
    c, dc = Q(c), Q(dc)
    assert 0 < dc < c - 1 and c + dc < 13
    a, b = (1 - c - dc) / 12, (1 - c + dc) / 12
    known = [dict(j=0, g=E, n=1, name="vac", lo=str(a), hi=str(b))]
    cuts = {str(g): str(Q(cuts.get(g, 0))) for g in labels}
    assert cuts[str(X)] == "0" and all(0 <= Q(x) <= 3 for x in cuts.values())
    for g, d, r in entries:
        d, r = Q(d), Q(r)
        assert g in (E, O, T) and d > r > 0 and d + r <= Q(cuts[str(g)])
        known.append(
            dict(j=0, g=g, n=1, name="s" + str(len(known)), lo=str(a + d - r), hi=str(b + d + r))
        )
    st = dict(
        version=1,
        stage=0,
        base={},
        family="zpair",
        gauge=False,
        mode="pair",
        cut=str(max(map(Q, cuts.values()))),
        cuts=cuts,
        known=known,
    )
    if Q(st["cut"]) > 1:
        st["scalar_cut"] = True
    assert Q(st["cut"]) > 0 and vac(st) == (a, b)
    for g in (E, O, T):
        assert cutoff(st, g) == Q(cuts[str(g)])
        assert floor(st, 0, g) == a + Q(cuts[str(g)]) and not has_cur(st, 0, g)
        assert floor(st, 2, g) == a + 1 and has_cur(st, 2, g)
    assert cutoff(st, X) == 0 and floor(st, 1, X) == a + Q(1, 2) and has_cur(st, 1, X)
    return st
