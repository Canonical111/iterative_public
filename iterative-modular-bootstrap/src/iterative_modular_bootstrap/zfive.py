"""Order / disorder sectors for a self-dual Z5 symmetry.
An integer k labels signed spin k/5. Only k divisible by five is physical.
This file has no weights, chiral algebra or rationality assumptions.
"""

from fractions import Fraction as Q

den = 5


def reflect(t, g):
    return 1


labels = {
    1: (0, 0),
    2: (0, 1),
    3: (0, 2),
    4: (1, 1),
    5: (1, -1),
    6: (2, 2),
    7: (2, -2),
    8: (1, 2),
    9: (1, -2),
}
parity = {1: 1, 2: 2, 3: 3, 4: 5, 5: 4, 6: 7, 7: 6, 8: 9, 9: 8}


def members(g):
    x, y = labels[g]
    return sorted({(s * a, s * b) for s in (-1, 1) for a, b in [(x, y), (y, x)]})


mult = {g: len(members(g)) for g in labels}
m = {g: x * y for g, (x, y) in labels.items()}
assert sum(mult.values()) == 25


def channel(k, g):
    return g in labels and (k - m[g]) % 5 == 0


def keys(last):
    return [(k, g) for k in range(last + 1) for g in labels if channel(k, g)]


def sign(k, g):
    assert channel(k, g)
    return (-1) ** ((k - m[g]) // 5)


def index(t, l, r):
    # i has two possible rotation phases, rho has three.
    return (l + r) % 2 if t == 0 else 2 + (l - r) % 3


def rows(li, lr, use):
    assert len(use) == 5 and all(all(g in labels for g in seq) for seq in use)
    return [
        (t, n - r, r, y)
        for t, L in enumerate([li, lr])
        for n in range(L + 1)
        for r in range(n // 2 + 1)
        for y in use[index(t, n - r, r)]
    ]


def matrix(cos):
    # cos(z) here denotes cos(pi*z).
    out = {}
    for y, (a, b) in labels.items():
        for g in labels:
            f = sum(cos(Q(2 * (a * t + b * r), 5)) for r, t in members(g)) / 5
            for h in range(5):
                phase = (-1) ** h if h < 2 else cos(Q((m[g] + m[y]), 5) + Q(2 * (h - 2), 3))
                out[h, y, g] = int(g == y) - f * phase
    return out


def short(k, g, which):
    assert channel(k, g)
    if which == "vac":
        assert k == 0 and g == 1
        return [(0, 1, 0, 1), (5, 1, 1, -1), (0, 1, 2, 1)]
    assert which in ("short", "long")
    if which == "long":
        return [(k, g, 0, 1)]
    assert k
    return [(k, g, 0, 1), (abs(k - 5), g if k >= 5 else parity[g], 1, -2 if k == 5 else -1)]
