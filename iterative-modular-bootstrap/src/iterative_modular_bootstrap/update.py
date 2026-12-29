"""Exact implications of verified one-sided inequalities."""

import math
from copy import deepcopy
from fractions import Fraction as Q

from .common import cutoff, floor, has_cur, spin, symmetry, tag, vac
from .witness import Contradiction, intersect, objective


def directed(cand, bound):
    # Positive tests return a closed-prefix upper bound. Negative tests
    # return an open-prefix lower bound, since at the border F>=0 too.
    if type(cand["sgn"]) is not int or cand["sgn"] not in (1, -1):
        raise ValueError("Invalid sign")
    return cand["sgn"] * math.floor(Q(bound))


def update(st, proofs, only_exact=True):
    proofs = tuple(proofs)
    for w, b in proofs:
        objective(st, w)
        if type(b) not in (int, str, Q):
            raise ValueError("Expected an exact bound")
        Q(b)
    new = deepcopy(st)
    new["stage"] += 1
    old = st["known"]
    changed = []
    for w, bound in proofs:
        if w["kind"] == "delta":
            (k,) = w["key"]
            lo, hi = map(Q, st["deltas"][k - 1])
            x = (lo + hi + w["sgn"] * Q(bound) * (hi - lo)) / 2
            band = new["deltas"][k - 1]
            if w["sgn"] > 0:
                band[1] = str(min(x, Q(band[1])))
            else:
                band[0] = str(max(x, Q(band[0])))
            intersect(f"Scalar dimension {k}", Q(band[0]), Q(band[1]))
            continue
        if w["kind"] != "move":
            continue
        (k,) = w["key"]
        row = old[k]
        r = new["known"][k]
        lo, hi = Q(row["lo"]), Q(row["hi"])
        u = (lo + hi + w["sgn"] * Q(bound) * (hi - lo)) / 2
        if w["sgn"] > 0:
            r["hi"] = str(min(Q(r["hi"]), u))
        else:
            r["lo"] = str(max(Q(r["lo"]), u))
        intersect(r["name"], Q(r["lo"]), Q(r["hi"]))
    if any(w["kind"] == "moment" for w, _ in proofs):
        from .moments import tighten

        tighten(st, new, proofs)
    # Current multiplicities can be bounded without assuming that a level
    # close to the endpoint is chiral. Once fixed, fold the short character
    # into the function of the same u0 as the vacuum on subsequent rounds.
    ckeys = sorted({tuple(w["key"]) for w, b in proofs if w["kind"] == "current"})
    for key in ckeys:
        assert symmetry(st) and has_cur(st, *key)
        maximum = []
        minimum = [0]
        for w, b in proofs:
            if tuple(w["key"]) != key:
                continue
            if w["kind"] in ("current", "count") and w["sgn"] == 1:
                maximum.append(directed(w, b))
            if w["kind"] == "current" and w["sgn"] == -1:
                minimum.append(directed(w, b))
        if maximum:
            intersect(f"Currents in channel {key}", max(minimum), min(maximum))
            if min(maximum) == max(minimum):
                new.setdefault("currents", []).append(
                    dict(j=key[0], g=key[1], stage=new["stage"], n=min(maximum))
                )
    if st.get("deltas"):
        from .correlated import propagate

        propagate(new)
    for row, r in zip(old, new["known"]):
        if r != row:
            changed.append(r["name"])
    keys = sorted({tuple(w["key"]) for w, b in proofs if w["kind"] == "count"})
    for key in keys:
        j, g = key
        prefix = tag(j, g)
        nshort = sum(
            r["n"]
            for r in new.get("currents", [])
            if (r["j"], r["g"]) == key and r["stage"] == new["stage"]
        )
        up = []
        down = []
        for w, b in proofs:
            if w["kind"] != "count" or tuple(w["key"]) != key:
                continue
            where = Q(w["border"])
            val = directed(w, b) - nshort
            if w["sgn"] > 0:
                if val < 0:
                    raise Contradiction(
                        f"Negative residual count in channel {key} through u={where}, upper bound {val}"
                    )
                up.append((where, val))
            elif val > 0:
                down.append((where, val))
        for a, m in up:
            for b, n in down:
                if a >= b and m < n:
                    raise Contradiction(
                        f"Channel {key} requires at least {n} below u={b} and at most {m} through u={a}"
                    )
        origin = floor(st, j, g)

        def bottom(i):
            return max([origin] + [a for a, n in up if n < i])

        def top(i):
            return min(b for b, n in down if n >= i)

        ranks = max([m for _, m in down] + [0])
        exact = max([m for m in range(1, ranks + 1) if bottom(m + 1) >= top(m)] + [0])
        n = exact if only_exact else ranks
        # Conservative promotion gate. Require an empty prefix above
        # the largest possible chiral endpoint, even for a resolved current.
        # This keeps the whole new shifted box in the long representation.
        if bottom(1) <= spin(st, j) + vac(st)[1]:
            n = 0
        for k in range(1, n + 1):
            lo, hi = bottom(k), top(k)
            assert hi > lo
            new.promote(
                dict(
                    j=j,
                    g=g,
                    name=f"r{new['stage']}_{prefix}_{k}",
                    n=1,
                    lo=str(lo),
                    hi=str(hi),
                    exact_prefix=bool(k <= exact),
                    stage=new["stage"],
                )
            )
        if bottom(n + 1) > origin:
            new["base"][prefix] = str(bottom(n + 1))
    return new, changed


def sector_role(st, g):
    """Domain of a slot. The untwisted even sector enters both physical traces."""
    if st.get("family") == "zpair":
        return {1: "shared", -1: "parent", 3: "gauged", 2: "defect"}[g]
    if st.get("family") == "so37" and g > 4:
        return "defect"
    if st.get("family") == "pf5" and g > 3:
        return "defect"
    if st.get("family") == "z2" and g == 2:
        return "defect"
    return "bulk"


def summary(st):
    """Exact rational endpoints. Intersect with every physical scalar input."""
    lo, hi = vac(st)
    result = []
    for i, r in enumerate(st["known"]):
        if i == 0:
            x, y = 1 - 12 * hi, 1 - 12 * lo
        else:
            x = max(Q(r["lo"]) - hi, spin(st, r["j"]))
            y = Q(r["hi"]) - lo
            if r.get("stage"):
                x = max(x, cutoff(st, r["g"], r["j"]))
            if i <= len(st.get("deltas", [])):
                a, b = map(Q, st["deltas"][i - 1])
                x = max(x, a)
                y = min(y, b)
        intersect(r["name"], x, y)
        result.append(
            dict(
                name=r["name"],
                stage=r.get("stage", 0),
                role=sector_role(st, r["g"]) if i else "vacuum",
                rank=st._labels[i][2] if i else "",
                spin=str(spin(st, r["j"])),
                sector=r["g"] if st["gauge"] or symmetry(st) else 0,
                lower=str(x),
                upper=str(y),
                width=str(y - x),
                exact_prefix=r.get("exact_prefix", True),
            )
        )
    return result
