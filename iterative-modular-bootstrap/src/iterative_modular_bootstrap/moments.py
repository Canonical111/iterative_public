"""Certified two-level update. Copy labels are sector ranks in increasing u.
No unnecessary independence of moment estimates is assumed.
"""

import math
from collections import defaultdict
from fractions import Fraction as Q

from .ranks import require_pair
from .witness import intersect


def pairs(st, close=0):
    groups = defaultdict(list)
    for i, r in enumerate(st["known"][1:], 1):
        groups[r["j"], r["g"]].append(i)
    found = []
    for rows in groups.values():
        for i, j in zip(rows, rows[1:]):
            x, y = st["known"][i], st["known"][j]
            if st.get("unranked") and bool(x.get("stage")) != bool(y.get("stage")):
                continue
            gap = Q(y["lo"]) - Q(x["hi"])
            width = max(Q(x["hi"]) - Q(x["lo"]), Q(y["hi"]) - Q(y["lo"]))
            if gap <= 0 or (close and gap < Q(str(close)) * width):
                found.append((i, j))
    return found


def frame(st, indices):
    i, j = indices
    require_pair(st, i, j)
    r = st["known"][i]
    q = st["known"][j]
    lo = min(Q(r["lo"]), Q(q["lo"]))
    hi = max(Q(r["hi"]), Q(q["hi"]))
    assert hi > lo
    return (lo + hi) / 2, (hi - lo) / 2


def relative(st, indices, k):
    # On normalized coordinates of one listed rank u=mean+width*t,
    # its coordinate in the common box is a+b*t.
    mid, r = frame(st, indices)
    x = st["known"][k]
    lo, hi = Q(x["lo"]), Q(x["hi"])
    return ((lo + hi) / 2 - mid) / r, (hi - lo) / (2 * r)


def root(x, up):
    assert x >= 0
    den = 10**45
    i = math.isqrt((x.numerator * den * den) // x.denominator)
    z = Q(i + int(up), den)
    assert z * z >= x if up else z * z <= x
    return z


def tighten(st, new, proofs):
    moments = {}
    for w, b in proofs:
        if w["kind"] != "moment":
            continue
        k = tuple(w["key"])
        p = w["power"]
        s = w["sgn"]
        limits = moments.setdefault(k, {1: [Q(-1), Q(1)], 2: [Q(0), Q(1)]})
        if s == 1:
            limits[p][1] = min(limits[p][1], Q(b))
        else:
            limits[p][0] = max(limits[p][0], -Q(b))
    for k, limits in moments.items():
        mid, m = frame(st, k)
        a, b = limits[1]
        c, d = limits[2]
        intersect(f"Mean of {k}", a, b)
        intersect(f"Second moment of {k}", c, d)
        # The squared half splitting is reconstructed from the variance.
        vmin = max(Q(0), c - max(a * a, b * b))
        vmax = d - (0 if a <= 0 <= b else min(a * a, b * b))
        intersect(f"Variance of {k}", vmin, vmax)
        r, s = root(vmin, False), root(vmax, True)
        for j, x, y in [(k[0], a - s, b - r), (k[1], a + r, b + s)]:
            t = new["known"][j]
            lo = max(Q(t["lo"]), mid + m * x)
            hi = min(Q(t["hi"]), mid + m * y)
            intersect(t["name"], lo, hi)
            t.update(lo=str(lo), hi=str(hi))
