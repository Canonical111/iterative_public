"""Independent rational implications of previously checked inequalities.

Proof by containment. A claimed successor must contain all outcomes of the
inequalities and the physical prior. Nothing in a proposed contraction or
ledger is used to calculate the bound that justifies it.
"""

from collections import defaultdict
from fractions import Fraction as F
from math import isqrt

from records import (
    BULK,
    UNIT,
    exact,
    fingerprint,
    floors,
    integer,
    numeric,
    require,
    untag,
)


class Empty(Exception):
    """Only an implication of validated inequalities may raise this."""


def nonempty(a, b, why):
    if a > b:
        raise Empty(f"{why} requires {a} <= {b}")
    return a, b


def contained(inner, outer, why):
    require(
        outer[0] <= inner[0] <= inner[1] <= outer[1],
        f"Unjustified {why}. Required range {inner}, claimed {outer}",
    )


def intersect(a, b, label):
    return nonempty(max(a[0], b[0]), min(a[1], b[1]), label)


def interval(a, b):
    x, y = exact(a), exact(b)
    require(x <= y, "Malformed interval")
    return x, y


def band(r):
    return interval(r["lo"], r["hi"])


def sector(r):
    return integer(r["j"]), integer(r["g"])


def channels(family):
    # Allowed numerator for positive spin, reduced modulo the denominator.
    if family == "ordinary":
        return {1: 0}
    if family == "so37":
        colors = (0, 3, 1, 2)
        spin = {a: a * (a + 1) for a in colors}
        off = [(spin[a] - spin[b]) % 9 for a in colors for b in colors if a != b]
        return dict(enumerate([0] * 4 + off, 1))
    if family == "pf5":
        return dict(enumerate([0, 0, 0, 1, 4, 4, 1, 2, 3], 1))
    return {1: 0, -1: 0, 2: 1} | ({3: 0} if family == "zpair" else {})


def legal(family, key):
    j, g = key
    return 0 <= j <= 200000 and j % UNIT[family] == channels(family).get(g)


def frame(s):
    family = s.get("family", "ordinary")
    require(family in BULK, "Unknown family")
    require(
        s.get("gauge") is False
        and s.get("mode") == ("pair" if family == "zpair" else "3"),
        "Unrecognized trace convention",
    )
    require(integer(s["version"]) == 1 and integer(s["stage"]) >= 0, "Invalid schema")
    allowed = {
        "version",
        "stage",
        "known",
        "base",
        "cut",
        "gauge",
        "mode",
        "scalar_cut",
        "family",
        "cuts",
        "deltas",
        "currents",
    }
    require(set(s) <= allowed, "Unsupported state feature")
    require(
        s.get("scalar_cut", False) is (exact(s["cut"]) > 1),
        "Incorrect scalar-only cutoff flag",
    )
    require((family == "zpair") == ("cuts" in s), "Inconsistent sector cutoffs")
    if family == "zpair":
        require(
            set(s["cuts"]) == {"1", "-1", "2", "3"} and exact(s["cuts"]["2"]) == 0,
            "The auxiliary sector must have no assumed gap",
        )
    labels = set()
    require(type(s["known"]) is list and s["known"], "Missing vacuum")
    for k, x in enumerate(s["known"]):
        require(type(x) is dict and legal(family, sector(x)), "Unexpected slot")
        require(
            integer(x["n"]) == 1 and type(x["name"]) is str and x["name"] not in labels,
            "Repeated slot or multiplicity",
        )
        labels.add(x["name"])
        band(x)
        fields = {"name", "lo", "hi", "j", "g", "n"}
        if "stage" in x:
            fields.update(("stage", "exact_prefix"))
            require(
                0 < integer(x["stage"]) <= s["stage"]
                and type(x["exact_prefix"]) is bool,
                "Invalid promotion metadata",
            )
        require(set(x) == fields, f"Unexpected fields on slot {k}")
    require(
        type(s.get("deltas", [])) is list
        and len(s.get("deltas", [])) < len(s["known"]),
        "Invalid coupled bands",
    )
    for row in s.get("deltas", []):
        require(type(row) is list and len(row) == 2, "Bad difference band")
        interval(*row)
    bases = {untag(tag): exact(val) for tag, val in s["base"].items()}
    require(
        len(bases) == len(s["base"]) and all(legal(family, p) for p in bases),
        "Bad base channels",
    )
    shorts = {}
    require(type(s.get("currents", [])) is list, "Invalid list of resolved currents")
    for x in s.get("currents", []):
        key = sector(x)
        require(
            set(x) == {"j", "g", "n", "stage"}
            and legal(family, key)
            and key[0] > 0
            and key not in shorts,
            "Invalid current",
        )
        require(
            0 < integer(x["stage"]) <= s["stage"] and integer(x["n"]) >= 0,
            "Invalid current count",
        )
        shorts[key] = x["n"]
    return family, bases, shorts


def initial(s, problem):
    family, bases, shorts = frame(s)
    require(
        type(problem) is dict
        and set(problem)
        <= {"c", "dc", "dd", "centers", "charges", "coupled", "family", "cuts", "cut"},
        "Unknown initial hypothesis",
    )
    require(
        not bases and not shorts and s["stage"] == 0,
        "The initial spectrum must be unrefined",
    )
    require(family == problem.get("family", "ordinary"), "Unexpected symmetry")
    c, r = exact(problem["c"]), exact(problem["dc"])
    require(1 < c - r < c + r < 2, "Charge prior must be strictly inside (1,2)")
    prior = ((1 - c - r) / 12, (1 - c + r) / 12)
    vacuum = s["known"][0]
    require(
        sector(vacuum) == (0, 1) and vacuum["name"] == "vac" and band(vacuum) == prior,
        "Wrong vacuum or charge range",
    )
    cut = exact(problem["cut"])
    require(exact(s["cut"]) == cut >= 0, "Unexpected scalar gap")
    if family == "zpair":
        require(set(problem["cuts"]) <= {"1", "-1", "3"}, "Unexpected projected cutoff")
        gaps = {g: exact(problem["cuts"].get(str(g), "0")) for g in BULK[family]}
        require(
            max(gaps.values()) == cut and min(gaps.values()) >= 0,
            "Sector cutoffs inconsistent",
        )
    else:
        require("cuts" not in problem, "Unknown gap condition")
        gaps = dict.fromkeys(BULK[family], cut)
    require(gaps == floors(s), "The sector gaps do not match the problem")
    centers = problem["centers"]
    require(
        type(centers) is list and len(s["known"]) == 1 + len(centers),
        "Unexpected initial count",
    )
    sectors = problem.get("charges", [1] * len(centers) if family == "ordinary" else [])
    require(
        type(sectors) is list and len(sectors) == len(centers),
        "One label is required per input",
    )
    dimensions = []
    high = {}
    for idx, (entry, g, row) in enumerate(
        zip(centers, sectors, s["known"][1:], strict=True), 1
    ):
        require(
            integer(g) in gaps and sector(row) == (0, g) and row["name"] == f"s{idx}",
            f"Initial rank {idx} mislabeled",
        )
        if type(entry) is list:
            require(len(entry) == 2, "Bad scalar input")
            d, h = map(exact, entry)
        else:
            d, h = exact(entry), exact(problem["dd"])
        low, upper = d - h, d + h
        require(
            0 < low < upper <= gaps[g] and high.get(g, 0) <= low,
            "Missing order or invalid gap",
        )
        high[g] = upper
        require(
            band(row) == (prior[0] + low, prior[1] + upper), "Wrong shifted input band"
        )
        dimensions.append((low, upper))
    coupled = problem.get("coupled", True)
    require(type(coupled) is bool, "Invalid coupling flag")
    if coupled:
        require(
            [interval(*p) for p in s["deltas"]] == dimensions,
            "Wrong difference constraints",
        )
    else:
        require("deltas" not in s, "Unexpected difference constraints")


def floor_at(s, key, bases):
    j, g = key
    unshifted = F(j, UNIT[s.get("family", "ordinary")]) if j else floors(s)[g]
    a = unshifted + band(s["known"][0])[0]
    return max(a, bases.get(key, a))


def validate_witness(s, w, orders):
    family = s.get("family", "ordinary")
    allowed = {
        "kind",
        "orders",
        "key",
        "weights",
        "heat",
        "sgn",
        "refine",
        "border",
        "slopes",
        "use",
        "power",
    }
    require(type(w) is dict and set(w) <= allowed, "Unknown witness fields")
    require(type(w.get("refine", True)) is bool, "Invalid refinement flag")
    k = w["kind"]
    require(
        k in {"count", "current", "move", "delta", "moment"}
        and integer(w["sgn"]) in (-1, 1),
        "Invalid objective",
    )
    require(
        type(w["orders"]) is list and tuple(map(integer, w["orders"])) == orders,
        "Unexpected derivative orders",
    )
    require(type(w["key"]) is list, "A key must be a list")
    ids = tuple(map(integer, w["key"]))
    require(len(ids) == (1 if k in ("move", "delta") else 2), "Wrong key size")
    if k == "count":
        exact(w["border"])
    else:
        require(w.get("border", "") == "", "Unexpected count border")
    if k == "moment":
        i, j = ids
        require(
            integer(w["power"]) in (1, 2) and 0 < i < j < len(s["known"]),
            "Bad pair indices",
        )
        require(
            sector(s["known"][i]) == sector(s["known"][j]),
            "Moments need ordered ranks of one channel",
        )
    else:
        require("power" not in w, "Unexpected moment power")
    if k == "move":
        require(0 <= ids[0] < len(s["known"]), "No such displacement")
    if k == "delta":
        require(1 <= ids[0] <= len(s.get("deltas", [])), "No such coupled input")
    if k in ("current", "count"):
        require(legal(family, ids), "Unavailable channel")
        if k == "current":
            require(
                ids[0] > 0 and all(sector(x) != ids for x in s.get("currents", [])),
                "No unresolved current in this channel",
            )
    if "slopes" in w:
        require(
            len(w["slopes"]) == len(s.get("deltas", [])), "Multiplier count mismatch"
        )
    if family == "ordinary":
        require("use" not in w, "Trace projection on ordinary input")
    else:
        use = w["use"]
        require(type(use) is list and len(use) == 5, "Missing projection labels")
        for row in use:
            require(
                type(row) is list
                and len(row) == len(set(row))
                and all(integer(i) in channels(family) for i in row),
                "Invalid projection",
            )
    require(type(w["heat"]) is list and len(w["heat"]) > 0, "Missing thermal row")
    for k in ("weights", "heat", "slopes"):
        seq = w.get(k, [])
        require(type(seq) is list, "Invalid coefficient vector")
        for q in seq:
            numeric(q)


def proof_batch(s, batch, orders):
    require(
        type(batch) is dict
        and set(batch) == {"input", "certs"}
        and batch["input"] == fingerprint(s),
        "Batch does not belong to this input",
    )
    require(type(batch["certs"]) is list, "Invalid certificate list")
    for item in batch["certs"]:
        require(
            type(item) is dict and type(item["upper"]) is str, "Invalid witness record"
        )
        exact(item["upper"])
        validate_witness(s, item["witness"], orders)


def square_bounds(box):
    l, h = box
    return (F(0) if l <= 0 <= h else min(l * l, h * h), max(l * l, h * h))


def directed_root(x):
    """A rational sandwich with relative resolution beyond stored endpoints."""
    require(x >= 0, "Negative squared distance")
    # sqrt(p/q) = sqrt(p q)/q. The mesh contains every rational square root here.
    n = x.numerator * x.denominator
    width = 1 << 512
    k = isqrt(n * width * width)
    denom = width * x.denominator
    return F(k, denom), F(k + int(k * k != n * width * width), denom)


def limit(box, sign, upper, why):
    lo, hi = box
    return (
        nonempty(lo, min(hi, upper), why)
        if sign > 0
        else nonempty(max(lo, -upper), hi, why)
    )


def normalize(a, x):
    l, h = a
    require(l < h, "Degenerate displacement")
    return (2 * x - l - h) / (h - l)


def physical(a, x):
    return (a[0] + a[1] + (a[1] - a[0]) * x) / 2


def implied_bands(s, items):
    """Absolute intervals first, then ordered moments, then the star of scalar differences."""
    original = list(map(band, s["known"]))
    u = original[:]
    deltas = [interval(*d) for d in s.get("deltas", [])]
    old_delta = deltas[:]
    pairs = defaultdict(list)
    for item in items:
        w = item["witness"]
        k = w["kind"]
        if k == "moment":
            pairs[tuple(w["key"])].append((w["power"], w["sgn"], exact(item["upper"])))
        elif k in ("move", "delta"):
            sign = w["sgn"]
            i = w["key"][0] - (k == "delta")
            values, prior = (deltas, old_delta) if k == "delta" else (u, original)
            require(prior[i][0] < prior[i][1], "Degenerate movement")
            edge = physical(prior[i], sign * exact(item["upper"]))
            values[i] = limit(values[i], sign, sign * edge, f"{k} slot {i}")
    for (i, j), constraints in pairs.items():
        window = (
            min(original[i][0], original[j][0]),
            max(original[i][1], original[j][1]),
        )
        x, y = [tuple(normalize(window, v) for v in u[t]) for t in (i, j)]
        mean = ((x[0] + y[0]) / 2, (x[1] + y[1]) / 2)
        q = tuple((a + b) / 2 for a, b in zip(square_bounds(x), square_bounds(y)))
        for power, sign, value in constraints:
            if power == 1:
                mean = limit(mean, sign, value, "ordered pair mean")
            else:
                q = limit(q, sign, value, "ordered pair second moment")
        # The sorted roots of X^2-2 mean X+(2 mean^2-q) have half-spacing
        # sqrt(q-mean^2). The rank invariant establishes which is smaller.
        m2 = square_bounds(mean)
        variance = nonempty(
            max(F(0), q[0] - m2[1]), q[1] - m2[0], "ordered pair variance"
        )
        lower = directed_root(variance[0])[0]
        upper = directed_root(variance[1])[1]
        for k, lo, hi in (
            (i, mean[0] - upper, mean[1] - lower),
            (j, mean[0] + lower, mean[1] + upper),
        ):
            u[k] = intersect(
                u[k], (physical(window, lo), physical(window, hi)), f"pair slot {k}"
            )
    # In the difference graph all paths between leaves pass through v.
    for k, (a, b) in enumerate(deltas, 1):
        u[0] = intersect(u[0], (u[k][0] - b, u[k][1] - a), "common charge")
    lo, hi = u[0]
    for k, (a, b) in enumerate(deltas, 1):
        u[k] = intersect(u[k], (lo + a, hi + b), f"coupled slot {k}")
        deltas[k - 1] = intersect(
            (a, b), (u[k][0] - hi, u[k][1] - lo), f"input difference {k}"
        )
    return u, deltas


def tag(key):
    j, g = key
    return str(j) + ("m" if g == -1 else "p" if g == 1 else "q" + str(g))


class Counts:
    """Closed upper prefixes and open lower prefixes before adding new ranks."""

    def __init__(self, s, bases, key, items):
        self.key = key
        self.floor = floor_at(s, key, bases)
        j = F(key[0], UNIT[s.get("family", "ordinary")])
        self.current_lo, self.current_hi = [x + j for x in band(s["known"][0])]
        self.upper = []
        self.lower = []
        self.cmin = 0
        self.cmax = None
        for w, limit_ in items:
            sign = w["sgn"]
            # If sign*N <= r and N is integral, sign*N <= floor(r).
            n = sign * (limit_.numerator // limit_.denominator)
            if w["kind"] == "count":
                edge = exact(w["border"])
                if sign > 0:
                    self.upper.append((edge, n))
                else:
                    self.lower.append((edge, n))
                if sign < 0 or edge < self.current_hi:
                    continue
            if sign < 0:
                self.cmin = max(self.cmin, n)
            else:
                self.cmax = n if self.cmax is None else min(self.cmax, n)
        if self.floor > self.current_hi:
            self.cmax = 0 if self.cmax is None else min(self.cmax, 0)
        if self.cmax is not None:
            nonempty(self.cmin, self.cmax, f"current count {key}")
        for b, n in self.upper:
            nonempty(0, n, f"prefix count {key}")
            for a, m in self.lower:
                if a <= b:
                    nonempty(m, n, f"nested count {key}")
        for a, m in self.lower:
            if a <= self.floor:
                nonempty(m, 0, f"empty open prefix {key}")

    def remove_short(self, n):
        require(
            n == self.cmin == self.cmax, f"Unproved current multiplicity {self.key}"
        )
        self.upper = [
            (b, k - (n if b >= self.current_hi else 0)) for b, k in self.upper
        ]
        self.lower = [(b, k - (n if b > self.current_lo else 0)) for b, k in self.lower]

    def bottom(self, rank):
        return max([self.floor] + [b for b, n in self.upper if n < rank])

    def top(self, rank):
        possible = [b for b, n in self.lower if n >= rank]
        require(possible, f"Missing lower count for {self.key} rank {rank}")
        return min(possible)


def grouped(s, items):
    _, bases, _ = frame(s)
    channels_ = defaultdict(list)
    for item in items:
        w = item["witness"]
        if w["kind"] in ("count", "current"):
            channels_[tuple(w["key"])].append((w, exact(item["upper"])))
    return {key: Counts(s, bases, key, data) for key, data in channels_.items()}


def exclusion(s, items):
    # Never use a proposed output, solver exit status, or a parsing failure
    # as evidence of an exclusion.
    try:
        implied_bands(s, items)
        grouped(s, items)
    except Empty as reason:
        return str(reason)
    raise ValueError("No contradiction independently established")


def preserved(a, b):
    changing = {"known", "deltas", "base", "currents", "stage"}
    return fingerprint(
        {k: v for k, v in a.items() if k not in changing}
    ) == fingerprint({k: v for k, v in b.items() if k not in changing})


def transition(before, after, items, closed):
    _family, oldfloor, oldshort = frame(before)
    _, newfloor, newshort = frame(after)
    require(
        preserved(before, after) and after["stage"] == before["stage"] + 1,
        "Problem or stage changed",
    )
    u, d = implied_bands(before, items)
    old, new = before["known"], after["known"]
    require(
        len(new) >= len(old)
        and len(d) == len(after.get("deltas", []))
        and ("deltas" in before) == ("deltas" in after),
        "Required slots disappeared",
    )
    for idx, x in enumerate(old):
        y = new[idx]
        require(
            {k: v for k, v in x.items() if k not in ("lo", "hi")}
            == {k: v for k, v in y.items() if k not in ("lo", "hi")},
            "Identity of a rank changed",
        )
        contained(u[idx], band(y), x["name"])
        contained(band(y), band(x), "widened old slot")
    for i, entry in enumerate(d):
        reported = interval(*after["deltas"][i])
        contained(entry, reported, f"input dimension {i + 1}")
        contained(reported, interval(*before["deltas"][i]), "widened scalar interval")
    counts = grouped(before, items)
    oldcurr = before.get("currents", [])
    newcurr = after.get("currents", [])
    require(newcurr[: len(oldcurr)] == oldcurr, "A fixed short count changed")
    for row in newcurr[len(oldcurr) :]:
        key = sector(row)
        require(
            row["stage"] == after["stage"] and key in counts and key not in oldshort,
            "Unexpected current resolution",
        )
        counts[key].remove_short(row["n"])
    # A previously unlisted level at this step is the next lowest member
    # of its own channel. Its rank never depends on sorting band centers.
    promoted = defaultdict(list)
    for x in new[len(old) :]:
        key = sector(x)
        require(
            x.get("stage") == after["stage"] and key in counts, "Undocumented insertion"
        )
        promoted[key].append(x)
    for key, rows in promoted.items():
        c = counts[key]
        if key[0] and key not in newshort:
            require(
                c.bottom(1) > c.current_hi
                or any(n == 0 and b >= c.current_hi for b, n in c.upper),
                "A newly listed long rank could be a short state",
            )
        n = len(rows)
        # A closed prefix of length r includes all ranks 1,...,r. It
        # does not imply a closed count between each neighboring pair.
        proved_prefix = max(
            (r for r in range(1, n + 1) if c.top(r) <= c.bottom(r + 1)), default=0
        )
        require(
            not closed or proved_prefix == n, "An open count was presented as closed"
        )
        for rank, row in enumerate(rows, 1):
            require(
                row["name"] == f"r{after['stage']}_{tag(key)}_{rank}",
                "Promotion order changed",
            )
            require(
                row["exact_prefix"] is (rank <= proved_prefix),
                f"Prefix flag disagrees at {key} rank {rank}, closed through {proved_prefix}",
            )
            lo, hi = c.bottom(rank), c.top(rank)
            require(lo < hi, "Inconsistent rank inequalities")
            contained((lo, hi), band(row), f"new {key} rank {rank}")
    # Validate *every* new residual floor, even on channels without promotions.
    # An unreported floor may only be the kinematic one.
    for key in set(oldfloor) | set(newfloor) | set(promoted):
        previous = floor_at(before, key, oldfloor)
        claimed = floor_at(after, key, newfloor)
        kinematic = floor_at(after, key, {})
        logical = (
            counts[key].bottom(len(promoted[key]) + 1) if key in counts else previous
        )
        require(
            previous <= claimed <= max(logical, kinematic),
            f"Unjustified residual floor in {key}",
        )
