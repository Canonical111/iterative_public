"""Implications of signed counts and interval displacements only."""

import math
from fractions import Fraction as Q

from .common import digest, tag


def cause(st, batch):
    """Test previously verified move/count bounds. Unsupported data are inconclusive.

    Inspect the complete list first. A signed moment or dimension can have a
    negative upper bound without violating any occupation constraint.
    """
    if not isinstance(batch, dict) or batch.get("input") != digest(st):
        raise ValueError("Branch witnesses must refer to one matching state digest")
    proofs = tuple(batch["certs"])
    for record in proofs:
        witness = record["witness"]
        kind = witness.get("kind")
        if kind not in ("move", "count"):
            raise ValueError(f"Unsupported branch objective {kind!r}")
        key = witness["key"]
        if type(witness["sgn"]) is not int or witness["sgn"] not in (-1, 1):
            raise ValueError("Invalid witness direction")
        if not isinstance(key, (list, tuple)) or any(type(k) is not int for k in key):
            raise ValueError("Invalid witness key")
        if kind == "move" and (len(key) != 1 or not 0 <= key[0] < len(st["known"])):
            raise ValueError("Invalid movement target")
        if kind == "count":
            if len(key) != 2 or key[0] < 0:
                raise ValueError("Invalid count target")
            Q(witness["border"])
        Q(record["upper"])
    lo = [Q(-1) for r in st["known"]]
    hi = [Q(1) for r in st["known"]]
    counts = {}
    for p in proofs:
        w = p["witness"]
        b = Q(p["upper"])
        a = w["sgn"]
        if w["kind"] == "move":
            k = w["key"][0]
            if a > 0:
                hi[k] = min(hi[k], b)
            else:
                lo[k] = max(lo[k], -b)
            if lo[k] > hi[k]:
                return "disjoint " + st["known"][k]["name"]
        elif w["kind"] == "count":
            k = tuple(w["key"])
            if a > 0 and b < 0:
                return "negative count " + tag(*k)
            counts.setdefault(k, []).append((a, Q(w["border"]), a * math.floor(b)))
    for k, b in counts.items():
        if any(n < m and x >= y for a, x, n in b for e, y, m in b if a == 1 and e == -1):
            return "disjoint counts " + tag(*k)
    return ""
