"""File conventions and the only transport between Python and the MPFR worker."""

import hashlib
import json
import math
import re
from fractions import Fraction as F
from pathlib import Path


class Unverified(ValueError):
    """Input, arithmetic, or a logical implication could not be validated."""


def require(ok, why):
    if not ok:
        raise Unverified(why)


def integer(x):
    require(type(x) is int, f"Expected exact integer, got {x!r}")
    return x


def exact(x):
    require(type(x) in (str, int, F), "Use a rational string or integer")
    return F(x)


def numeric(x):
    if type(x) is float:
        require(math.isfinite(x), "Nonfinite coefficient")
        return F.from_float(x)
    return exact(x)


def unique(entries):
    result = dict(entries)
    require(len(entries) == len(result), "Duplicate field in JSON")
    return result


def finite(x):
    y = float(x)
    require(math.isfinite(y), "Nonfinite JSON number")
    return y


def decode(data):
    return json.loads(
        data, object_pairs_hook=unique, parse_constant=finite, parse_float=finite
    )


def read(path):
    return decode(Path(path).read_bytes())


def fingerprint(data):
    b = json.dumps(
        data, sort_keys=True, allow_nan=False, separators=(",", ":")
    ).encode()
    return hashlib.sha256(b).hexdigest()


def untag(s):
    m = re.fullmatch(r"(0|[1-9][0-9]*)(p|m|q[1-9][0-9]*)", s)
    require(m, f"Unknown channel tag {s!r}")
    k, t = m.groups()
    return int(k), 1 if t == "p" else -1 if t == "m" else int(t[1:])


BULK = {
    "ordinary": [1],
    "zpair": [1, -1, 3],
    "so37": [1, 2, 3, 4],
    "z2": [1, -1],
    "pf5": [1, 2, 3],
}
UNIT = {"ordinary": 1, "zpair": 2, "so37": 9, "z2": 2, "pf5": 5}


def floors(state):
    family = state.get("family", "ordinary")
    if family == "zpair":
        return {g: exact(state["cuts"][str(g)]) for g in BULK[family]}
    return {g: exact(state["cut"]) for g in BULK[family]}


def header(state, bits):
    tokens = ["Torus1", integer(bits), state.get("family", "ordinary")]
    cut = floors(state)
    tokens.append(len(cut))
    for g, val in cut.items():
        tokens.extend([g, val])
    tokens.append(len(state["known"]))
    for slot in state["known"]:
        tokens.extend(
            [
                integer(slot["j"]),
                integer(slot["g"]),
                exact(slot["lo"]),
                exact(slot["hi"]),
            ]
        )
    delta = state.get("deltas", [])
    tokens.append(len(delta))
    for a, b in delta:
        tokens.extend([exact(a), exact(b)])
    tokens.append(len(state["base"]))
    for key, b in state["base"].items():
        tokens.extend([*untag(key), exact(b)])
    shorts = state.get("currents", [])
    tokens.append(len(shorts))
    for x in shorts:
        tokens.extend([integer(x["j"]), integer(x["g"]), integer(x["n"])])
    return " ".join(map(str, tokens))


def encode(item):
    w = item["witness"]
    k = w["kind"]
    require(
        k in ("delta", "move", "moment", "count", "current"), "Unsupported objective"
    )
    key = w["key"]
    require(
        type(key) is list and len(key) == (1 if k in ("move", "delta") else 2),
        "Wrong key size",
    )
    require(type(item["upper"]) is str, "Invalid bound")
    require(w["sgn"] in (-1, 1), "Bad sign")
    border = exact(w["border"]) if k == "count" else 0
    vals = [
        k,
        integer(w["sgn"]),
        integer(key[0]),
        integer(key[1]) if len(key) == 2 else 0,
        integer(w.get("power", 0)),
        border,
        exact(item["upper"]),
    ]
    require(type(w["orders"]) is list and len(w["orders"]) == 2, "Orders missing")
    vals.extend(map(integer, w["orders"]))
    use = w.get("use", [[] for _ in range(5)])
    require(type(use) is list and len(use) == 5, "Selection list missing")
    for row in use:
        require(type(row) is list, "Invalid sector list")
        vals.append(len(row))
        vals.extend(map(integer, row))
    for seq in [w["heat"], w["weights"], w.get("slopes", [])]:
        require(type(seq) is list, "Invalid coefficient vector")
        vals.append(len(seq))
        vals.extend(map(numeric, seq))
    return " ".join(map(str, vals))
