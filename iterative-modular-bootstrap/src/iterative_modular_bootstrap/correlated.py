"""Optional retention of the c shift shared by every input scalar.
For each i let v = (1-c)/12 and d_i = u_i - v in [l_i,h_i].
Any real lambda_i may be added as lambda_i (u_i-v-d_i) to the
sum of known terms. The last term uses the exact interval support.
"""

from fractions import Fraction as Q

from .common import vac
from .witness import intersect


def attach(st, items, coupled):
    if coupled:
        st["deltas"] = [[str(Q(d) - Q(w)), str(Q(d) + Q(w))] for d, w, n in items]
        a, b = vac(st)
        assert len(st["known"]) == len(items) + 1
        for r, (l, h) in zip(st["known"][1:], st["deltas"]):
            assert r["j"] == 0 and r["n"] == 1 and Q(r["lo"]) == a + Q(l) and Q(r["hi"]) == b + Q(h)
    return st


def propagate(st):
    """Intersect all input bands with the consequences of the current bounds."""
    if not st.get("deltas"):
        return
    a, b = vac(st)
    slots = [(i + 1, Q(l), Q(h)) for i, (l, h) in enumerate(st["deltas"])]
    for i, l, h in slots:
        x = st["known"][i]
        a = max(a, Q(x["lo"]) - h)
        b = min(b, Q(x["hi"]) - l)
    intersect("Coupled vacuum shift", a, b)
    st["known"][0].update(lo=str(a), hi=str(b))
    for i, l, h in slots:
        x = st["known"][i]
        x.update(lo=str(max(Q(x["lo"]), a + l)), hi=str(min(Q(x["hi"]), b + h)))
        intersect(x["name"], Q(x["lo"]), Q(x["hi"]))


def add_columns(f):
    """Lift only the search problem. Every resulting slope is checked separately."""
    import numpy as np

    st = f.st
    n = len(st["deltas"])
    D = f.tr.shape[1]
    m = len(f.D)
    assert len(f.D) == len(st["known"]) and m > n

    def center(i):
        l, h = map(Q, [st["known"][i][s] for s in ("lo", "hi")])
        return (l + h) / 2, (h - l) / 2

    z, r = center(0)
    f.link_scales = []
    # Each added scalar interval has an independent epigraph row for -lambda_i*d_i.
    f.tr = np.pad(f.tr, ((0, 0), (0, n)))
    f.F = np.pad(f.F, ((0, 0), (0, n)))
    f.c = np.pad(f.c, (0, n))
    f.D = np.pad(f.D, ((0, n), (0, 0), (0, n)))
    if hasattr(f, "narrow"):
        f.narrow = np.r_[f.narrow[:m], np.zeros(n, bool)]
    for t, (l, h) in enumerate(st["deltas"]):
        lo, hi = Q(l), Q(h)
        a, b = center(t + 1)
        scale = max(b, r, (hi - lo) / 2)
        assert scale > 0
        f.link_scales.append(float(scale))
        f.D[0, :, D + t] = -float(r / scale) * f.cx
        f.D[t + 1, :, D + t] = float(b / scale) * f.cx
        f.D[m + t, :, D + t] = -float((hi - lo) / (2 * scale)) * f.cx
        f.c[D + t] = -float((a - z - (lo + hi) / 2) / scale)
