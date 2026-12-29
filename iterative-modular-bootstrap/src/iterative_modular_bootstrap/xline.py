"""Parity-resolved SO(3)_7 center sectors, standard unitary SU(2)_7 convention.

Physical labels 1,L,M,N have channel numbers 1,2,3,4.  All other
sectors are auxiliary. A spin numerator k always means J=k/9.
The integer j labelling an SU(2) representation is distinct from J.
The thermal multiplicities are functional coefficients, not degeneracies.
"""

from fractions import Fraction as Q

den = 9
family = "so37"
order = (0, 3, 1, 2)
names = {0: "1", 3: "L", 1: "M", 2: "N"}
labels = {i + 1: (j, j) for i, j in enumerate(order)}
labels.update(
    {i + 5: pair for i, pair in enumerate((a, b) for a in order for b in order if a != b)}
)
by_pair = {pair: g for g, pair in labels.items()}
parity = {g: by_pair[b, a] for g, (a, b) in labels.items()}
m = {g: a * (a + 1) - b * (b + 1) for g, (a, b) in labels.items()}
assert len(labels) == len(by_pair) == 16
assert {g for g in labels if m[g] % den == 0} == set(range(1, 5))
assert all(m[parity[g]] == -m[g] for g in labels)
thermal_cap = 20


def channel(k, g):
    return g in labels and (k - m[g]) % den == 0


def keys(last):
    return [(k, g) for k in range(last + 1) for g in labels if channel(k, g)]


def sign(k, g):
    assert channel(k, g)
    return (-1) ** ((k - m[g]) // den)


def reflect(t, g):
    return 1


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
    ]


def matrix(cos):
    # cos(q) means cos(pi*q). Form the two-sine product as a sum, so
    # every nonintegral argument is an exact rational even in the LP.
    out = {}
    for y, (a, b) in labels.items():
        for g, (c, d) in labels.items():
            u = (2 * a + 1) * (2 * c + 1)
            v = (2 * b + 1) * (2 * d + 1)
            s = 2 * (cos(Q(u - v, 9)) - cos(Q(u + v, 9))) / 9
            for h in range(5):
                phase = (-1) ** h if h < 2 else cos(Q(m[g] + m[y], 9) + Q(2 * (h - 2), 3))
                out[h, y, g] = int(g == y) - s * phase
    return out


def alternate(cos):
    # Independent tensor product via ordinary sine entries. Reconstruct
    # the phase from the two twists, with no precomputed signed lifts.
    s = {
        (a, b): 2 * cos(Q(1, 2) - Q((2 * a + 1) * (2 * b + 1), 9)) / 3 for a in order for b in order
    }
    out = {}
    for y, (a, b) in labels.items():
        for g, (c, d) in labels.items():
            p = Q((2 * a + 1) ** 2 - (2 * b + 1) ** 2 + (2 * c + 1) ** 2 - (2 * d + 1) ** 2, 36)
            for h in range(5):
                angle = Q(h) if h < 2 else p + Q(2 * (h - 2), 3)
                out[h, y, g] = int(g == y) - s[a, c] * s[b, d] * cos(angle)
    return out


def thermal(cos):
    # Rescale the (0,0) S-row. All direct coefficients >= 1, with the
    # reciprocal coefficient 1/S_00^2 bounded by thermal_cap. They are
    # invariant under reflection, also for the null of a chiral primary.
    d = {j: 1 + 2 * sum(cos(Q(2 * k, 9)) for k in range(1, j + 1)) for j in order}
    mult = {g: d[a] * d[b] for g, (a, b) in labels.items()}
    dual = 9 / (2 * (1 - cos(Q(2, 9))))
    assert all(1 <= x < thermal_cap for x in mult.values()) and 0 < dual < thermal_cap
    return mult, dual


def short(k, g, which):
    assert channel(k, g)
    if which == "vac":
        assert k == 0 and g == 1
        return [(0, 1, 0, 1), (9, 1, 1, -1), (0, 1, 2, 1)]
    if which == "long":
        return [(k, g, 0, 1)]
    assert k and which == "short"
    return [(k, g, 0, 1), (abs(k - 9), g if k >= 9 else parity[g], 1, -2 if k == 9 else -1)]
