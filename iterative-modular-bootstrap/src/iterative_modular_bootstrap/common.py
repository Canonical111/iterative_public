"""File helpers and exact rational definitions. The moving coordinate is u=Delta-(c-1)/12."""

import csv
import hashlib
import json
import math
import multiprocessing as mp
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

tic = time.perf_counter()


def echo(*a):
    print(f"{time.perf_counter() - tic:8.2f}s", *a, flush=True)


def save(file, data):
    p = Path(file)
    tmp = p.with_suffix(".temp")
    tmp.write_text(json.dumps(data, sort_keys=True, allow_nan=False) + "\n")
    tmp.replace(p)


def _unique(pairs):
    ret = {}
    for key, value in pairs:
        if key in ret:
            raise ValueError(f"Duplicate JSON key {key!r}")
        ret[key] = value
    return ret


def _nonfinite(value):
    raise ValueError(f"Nonfinite JSON number {value!r}")


def _finite_float(value):
    number = float(value)
    if not math.isfinite(number):
        _nonfinite(value)
    return number


def read(file):
    return json.loads(
        Path(file).read_text(),
        object_pairs_hook=_unique,
        parse_constant=_nonfinite,
        parse_float=_finite_float,
    )


def digest(data):
    return hashlib.sha256(
        json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


def table(name, rows):
    if not rows:
        return
    with Path(name).open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def workers():
    """Use one process by default. On Linux Slurm jobs, respect the allocation."""
    if sys.platform != "linux":
        return 1
    capacity = len(os.sched_getaffinity(0))
    n = min(
        capacity,
        int(os.getenv("SLURM_CPUS_PER_TASK", "1")),
        int(os.getenv("SLURM_CPUS_ON_NODE", "1")),
    )
    if n < 1:
        raise RuntimeError("No CPU allocated")
    return n


def par(task, xs):
    n = min(len(xs), workers())
    if n <= 1:
        return list(map(task, xs))
    with ProcessPoolExecutor(n, mp_context=mp.get_context("fork")) as p:
        return list(p.map(task, xs))


def specs(li, lr, gauge):
    return [
        (t, k - m, m)
        for t, L in [(0, li), (1, lr)]
        for k in range(L + 1)
        for m in range(k // 2 + 1)
        if (k % 2 if not t else (gauge or (k - 2 * m) % 3))
    ]


def sectors(st):
    return [1, -1] if st["gauge"] else [1]


def tag(j, g):
    if g == 0:
        return str(j) + "both"
    if g > 1:
        return f"{j}q{g}"
    return str(j) + ("p" if g == 1 else "m")


def spin(st, j):
    family = st.get("family")
    if family == "pf5":
        return Q(j, 5)
    if family in ("z2", "zpair"):
        return Q(j, 2)
    if family == "so37":
        return Q(j, 9)
    return j


def symmetry(st):
    if st.get("family") == "pf5":
        from . import zfive

        return zfive
    if st.get("family") == "z2":
        from . import ztwo

        return ztwo
    if st.get("family") == "zpair":
        from . import zpair

        return zpair
    if st.get("family") == "so37":
        from . import xline

        return xline
    assert not st.get("family")
    return None


def cutoff(st, g, j=0):
    if j and st.get("scalar_cut"):
        return Q(0)
    # The input gap is a statement about physical bulk primaries only.
    if st.get("family") == "zpair":
        return Q(st["cuts"][str(g)])
    if st.get("family") == "so37" and g >= 5:
        return Q(0)
    return (
        Q(0)
        if ((st.get("family") == "pf5" and g >= 4) or (st.get("family") == "z2" and g == 2))
        else Q(st["cut"])
    )


def vac(st):
    return Q(st["known"][0]["lo"]), Q(st["known"][0]["hi"])


def floor(st, j, g):
    # Shifted floor of the unlisted states. A chiral short representation is
    # treated separately, and remains possible until excluded for all c.
    return max(
        Q(st["base"].get(tag(j, g), vac(st)[0])), max(spin(st, j), cutoff(st, g, j)) + vac(st)[0]
    )


def has_cur(st, j, g):
    if j == 0:
        return False
    if any((x["j"], x["g"]) == (j, g) for x in st.get("currents", [])):
        return False
    return spin(st, j) >= cutoff(st, g, j) and floor(st, j, g) <= spin(st, j) + vac(st)[1]


def pieces(j, g, kind):
    if kind == "vac":
        return [(0, 1, 0, 1), (1, 1, 1, -1), (0, 1, 2, 1)]
    if kind == "short":
        return [(j, g, 0, 1), (abs(j - 1), g, 1, -2 if j == 1 else -1)]
    assert kind == "long"
    return [(j, g, 0, 1)]
