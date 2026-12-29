"""Full Z2 modular transform of the T1 assumptions.

E and O are the physical charge traces. Self gauging identifies O with
the invariant twisted trace. X is the remaining twisted trace and has
spin k/2, k odd. No X levels or gaps are specified. A row includes both
orientations. The reflected X term at rho has the opposite sign.
"""

from fractions import Fraction as Q

den = 2
labels = {1: (0, 0), -1: (0, 1), 2: (1, 1)}
parity = {1: 1, -1: -1, 2: 2}
mult = {1: 1, -1: 2, 2: 1}
m = {1: 0, -1: 0, 2: 1}


def channel(k, g):
    return g in labels and (k - m[g]) % 2 == 0


def keys(last):
    return [(k, g) for k in range(last + 1) for g in labels if channel(k, g)]


def sign(k, g):
    assert channel(k, g)
    return (-1) ** ((k - m[g]) // 2)


def reflect(t, g):
    return -1 if t and g == 2 else 1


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
        if not (t and n == 2 * r and y == 2)
    ]


def matrix(cos):
    # B_y = sum F_yg exp[i pi (m_y+m_g)/2 + 2 pi i (l-r)/3] B_g.
    # B is real after removing the common rho phase of each channel.
    F = {1: {1: 1, -1: 2, 2: 1}, -1: {1: 1, -1: 0, 2: -1}, 2: {1: 1, -1: -2, 2: 1}}

    def phase(h, y, g):
        return (-1) ** h if h < 2 else cos(Q(m[g] + m[y], 2) + Q(2 * (h - 2), 3))

    return {
        (h, y, g): int(g == y) - phase(h, y, g) * F[y][g] / 2
        for h in range(5)
        for y in labels
        for g in labels
    }


def short(k, g, which):
    assert channel(k, g)
    if which == "vac":
        assert k == 0 and g == 1
        return [(0, 1, 0, 1), (2, 1, 1, -1), (0, 1, 2, 1)]
    assert which in ("short", "long")
    if which == "long":
        return [(k, g, 0, 1)]
    assert k
    return [(k, g, 0, 1), (abs(k - 2), g, 1, -2 if k == 2 else -1)]
