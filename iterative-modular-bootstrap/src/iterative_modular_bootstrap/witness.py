"""Checks shared by the optimizer, the alternate replay and exact updates.

An integer-valued float is unsafe as a sign or index. In particular,
multiplication by 1.0 coerces a Fraction to binary64 before rounding.
"""

from fractions import Fraction as Q
from numbers import Real

from .common import has_cur, symmetry
from .ranks import require_pair


class Contradiction(ValueError):
    """Exact implications of accepted inequalities have an empty intersection.

    Only a separate arithmetic replay can turn this into an exclusion.
    """


def intersect(label, lo, hi):
    if lo > hi:
        raise Contradiction(f"{label} has lower bound {lo} above upper bound {hi}")


def _vector(seq, name):
    if not isinstance(seq, (list, tuple)) or not seq:
        raise ValueError(f"Expected a nonempty vector for {name}")
    for x in seq:
        if isinstance(x, bool) or not isinstance(x, (Real, str)):
            raise ValueError(f"Invalid coefficient in {name}")
        Q(x)  # Also rejects nonfinite or ill-formed coefficients.


def objective(st, w):
    if not isinstance(w, dict):
        raise ValueError("Missing witness object")
    k = w.get("kind")
    if k not in ("count", "current", "delta", "move", "moment"):
        raise ValueError(f"Unsupported objective {k!r}")
    if type(w.get("sgn")) is not int or w["sgn"] not in (-1, 1):
        raise ValueError("The witness sign must be an integer +1 or -1")
    key = w.get("key")
    if (
        type(key) is not list
        or len(key) != (1 if k in ("move", "delta") else 2)
        or any(type(t) is not int for t in key)
    ):
        raise ValueError(f"Invalid integer key for {k}")
    if k == "moment":
        require_pair(st, *key)
        if type(w.get("power")) is not int or w["power"] not in (1, 2):
            raise ValueError("A moment requires integer power 1 or 2")
    elif "power" in w:
        raise ValueError("Unexpected moment power")
    if k == "move" and not 0 <= key[0] < len(st["known"]):
        raise ValueError("Invalid movement target")
    if k == "delta" and not 1 <= key[0] <= len(st.get("deltas", [])):
        raise ValueError("Invalid dimension target")
    if k in ("count", "current"):
        j, g = key
        family = symmetry(st)
        if j < 0 or not (family.channel(j, g) if family else g == 1):
            raise ValueError("Invalid count channel")
        if k == "count":
            if type(w.get("border")) not in (str, int, Q):
                raise ValueError("Expected an exact count border")
            Q(w["border"])
        elif not family or j == 0 or not has_cur(st, j, g):
            raise ValueError("No unresolved current in this channel")


def witness(st, w):
    objective(st, w)
    allowed = {
        "kind",
        "orders",
        "sgn",
        "key",
        "heat",
        "weights",
        "slopes",
        "refine",
        "border",
        "use",
        "power",
    }
    if set(w) - allowed:
        raise ValueError(f"Unknown witness fields {sorted(set(w) - allowed)}")
    orders = w.get("orders")
    if (
        type(orders) is not list
        or len(orders) != 2
        or any(type(n) is not int or not 1 <= n <= 301 for n in orders)
    ):
        raise ValueError("Expected two integer orders in [1,301]")
    if "refine" in w and type(w["refine"]) is not bool:
        raise ValueError("refine must be boolean")
    if w["kind"] != "count" and w.get("border", "") != "":
        raise ValueError("Unexpected border")
    _vector(w.get("heat"), "heat")
    _vector(w.get("weights"), "weights")
    if "slopes" in w or w["kind"] == "delta":
        _vector(w.get("slopes"), "slopes")
        if len(w["slopes"]) != len(st.get("deltas", [])):
            raise ValueError("Expected one multiplier for every coupled dimension")
    family = symmetry(st)
    if family:
        rows = w.get("use")
        if (
            type(rows) is not list
            or len(rows) != 5
            or any(
                type(r) is not list
                or any(type(g) is not int or g not in family.labels for g in r)
                or len(set(r)) != len(r)
                for r in rows
            )
        ):
            raise ValueError("Invalid row selection in line equations")
    elif "use" in w:
        raise ValueError("Unexpected line labels for an ordinary torus")
