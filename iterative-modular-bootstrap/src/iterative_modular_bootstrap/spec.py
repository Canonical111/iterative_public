"""Validate problem data and convert exact physical dimensions to shifted intervals."""

from fractions import Fraction
from math import ceil, isfinite

from . import zpair
from .common import symmetry, vac
from .correlated import attach
from .ranks import RankedState, target_key

SECTORS = {
    "ordinary": (1,),
    "so37": (1, 2, 3, 4),
    "zpair": (1, -1, 3),
    "z2": (1, -1),
    "pf5": (1, 2, 3),
}
PROBLEM_KEYS = {"c", "dc", "dd", "centers", "cut", "cuts", "charges", "family", "coupled"}
SEARCH_KEYS = set(
    """J accurate box carry checkpoint delta_targets dz early exact feescale filter
free_ids freeze_deltas full global_orders grid jmax keys known_polish lean li limit lr margin
max_cells maxiter moments move_goal move_seed neighbor_spins nlo pair polish polish_span
probe_all refine reg remove_slow short_nodes steps targets thermal truncate warm with_null
current short_slack adaptive_repair hybrid_repair reuse_basis move close_pairs bits""".split()
)
DEFAULTS = {
    "li": 13,
    "lr": 9,
    "accurate": True,
    "thermal": True,
    "warm": True,
    "hybrid_repair": True,
    "reuse_basis": True,
    "full": False,
    "jmax": 2,
    "move_seed": True,
    "moments": True,
    "move_goal": 0.975,
    "reg": 5e-8,
    "box": 420,
    "exact": True,
    "refine": True,
    "nlo": 11,
    "polish": 2,
    "known_polish": 4,
    "max_cells": 18000,
    "checkpoint": True,
}


def rational(x, label):
    """Never silently accept binary floating point for a physical input."""
    if not isinstance(x, str):
        raise ValueError(f"{label} must be a quoted decimal or fraction")
    try:
        return Fraction(x)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError(f"Invalid {label} {x!r}") from exc


def _fields(obj, allowed, required=()):
    if not isinstance(obj, dict):
        raise ValueError("Expected a JSON object")
    extra = set(obj) - allowed
    missing = set(required) - set(obj)
    if extra:
        raise ValueError(f"Unknown keys {sorted(extra)}")
    if missing:
        raise ValueError(f"Missing keys {sorted(missing)}")


def initial(problem):
    """One required copy per supplied scalar band, plus the vacuum."""
    _fields(problem, PROBLEM_KEYS, ("c", "dc", "centers", "cut"))
    c = rational(problem["c"], "c")
    dc = rational(problem["dc"], "dc")
    if not dc > 0 or not 1 < c - dc < c + dc < 2:
        raise ValueError("Require a positive half-width and a charge range strictly inside (1,2)")
    cut = rational(problem["cut"], "cut")
    if not 0 < cut <= 3:
        raise ValueError("Scalar cutoff must be in (0,3]")
    fam = problem.get("family", "ordinary")
    if fam not in SECTORS:
        raise ValueError(f"Unknown modular system {fam!r}")
    centers = problem["centers"]
    if not isinstance(centers, list):
        raise ValueError("centers must be an array")
    charges = problem.get("charges", [1] * len(centers) if fam == "ordinary" else None)
    if not isinstance(charges, list) or len(charges) != len(centers):
        raise ValueError("Supply a sector for every scalar")
    if any(type(g) is not int or g not in SECTORS[fam] for g in charges):
        raise ValueError(f"Invalid scalar sector for {fam}")
    if type(problem.get("coupled", True)) is not bool:
        raise ValueError("coupled must be boolean")
    if fam == "zpair":
        cuts = problem.get("cuts")
        _fields(cuts, {"1", "-1", "3"})
        radii = {int(k): rational(v, "sector cutoff") for k, v in cuts.items()}
        if not radii or min(radii.values()) < 0 or max(radii.values()) != cut:
            raise ValueError("cut must equal the largest of the nonnegative sector cutoffs")
    else:
        if "cuts" in problem:
            raise ValueError("Only zpair uses separate sector cutoffs")
        radii = {g: cut for g in SECTORS[fam]}
    entries = []
    last = {}
    for i, (x, g) in enumerate(zip(centers, charges, strict=True), 1):
        if isinstance(x, list) and len(x) == 2:
            d, r = x
        elif isinstance(x, str):
            d, r = x, problem.get("dd")
        else:
            raise ValueError(f"Invalid center at slot {i}")
        a = rational(d, "dimension")
        b = rational(r, "half-width")
        if not a > b > 0 or a + b > radii.get(g, 0):
            raise ValueError(
                f"Slot {i} must have positive lower edge and width and end at or below its sector cutoff"
            )
        if a - b < last.get(g, 0):
            raise ValueError(f"Overlapping or unsorted bands in sector {g}")
        last[g] = a + b
        entries.append((d, r, g))
    if fam == "zpair":
        st = zpair.make(c, dc, [(g, d, r) for d, r, g in entries], radii)
    else:
        lo, hi = (1 - c - dc) / 12, (1 - c + dc) / 12
        rows = [dict(j=0, g=1, n=1, name="vac", lo=str(lo), hi=str(hi))]
        for i, (d, r, g) in enumerate(entries, 1):
            rows.append(
                dict(
                    j=0,
                    g=g,
                    n=1,
                    name=f"s{i}",
                    lo=str(lo + Fraction(d) - Fraction(r)),
                    hi=str(hi + Fraction(d) + Fraction(r)),
                )
            )
        st = dict(
            version=1, stage=0, base={}, cut=problem["cut"], gauge=False, mode="3", known=rows
        )
        if fam != "ordinary":
            st["family"] = fam
        if cut > 1:
            st["scalar_cut"] = True
        assert vac(st) == (lo, hi)
    # Every listed scalar ends at or below the residual floor in its
    # sector and the list was checked in physical dimension order.
    return RankedState(attach(st, entries, problem.get("coupled", True)))


def validate_plan(plan):
    _fields(plan, {"problem", "common", "rounds"}, ("problem", "rounds"))
    start = initial(plan["problem"])
    if not isinstance(plan["rounds"], list) or not plan["rounds"]:
        raise ValueError("Provide at least one round")
    common = plan.get("common", {})
    _fields(common, SEARCH_KEYS)
    rounds = []
    for opt in plan["rounds"]:
        _fields(opt, SEARCH_KEYS)
        cfg = DEFAULTS | common | opt
        for k in ["li", "lr"]:
            if type(cfg[k]) is not int or not 3 <= cfg[k] <= 301:
                raise ValueError(f"Invalid order {k}")
        if type(cfg["jmax"]) is not int or cfg["jmax"] < 0:
            raise ValueError("jmax must be a nonnegative integer")
        for k in (
            "thermal",
            "accurate",
            "checkpoint",
            "exact",
            "moments",
            "warm",
            "move_seed",
            "refine",
            "full",
        ):
            if type(cfg[k]) is not bool:
                raise ValueError(f"{k} must be boolean")
        for k in ("reg", "box", "move_goal"):
            if type(cfg[k]) not in (float, int) or not isfinite(cfg[k]) or cfg[k] <= 0:
                raise ValueError(f"Invalid {k}")
        if cfg["move_goal"] > 1:
            raise ValueError("move_goal cannot exceed one")
        if "grid" in cfg:
            grid = cfg["grid"]
            if (
                not isinstance(grid, list)
                or not grid
                or not all(type(x) in (int, float) and x > 0 and isfinite(x) for x in grid)
                or sorted(set(grid)) != grid
            ):
                raise ValueError("grid must increase strictly and contain positive offsets")
        _validate_options(start, cfg)
        if any(
            type(i) is not int or not 1 <= i <= len(start.get("deltas", []))
            for i in cfg.get("delta_targets", [])
        ):
            raise ValueError("delta_targets must index coupled scalar bands")
        rounds.append(cfg)
    return start, rounds


def _validate_options(start, cfg):
    for name in [
        "early",
        "freeze_deltas",
        "lean",
        "pair",
        "probe_all",
        "remove_slow",
        "truncate",
        "with_null",
        "current",
        "short_slack",
        "adaptive_repair",
        "hybrid_repair",
        "reuse_basis",
        "move",
    ]:
        if name in cfg and type(cfg[name]) is not bool:
            raise ValueError(f"{name} must be boolean")
    for name in (
        "steps",
        "maxiter",
        "limit",
        "nlo",
        "short_nodes",
        "max_cells",
        "J",
        "bits",
        "carry",
        "known_polish",
        "polish",
    ):
        if name not in cfg:
            continue
        floor = {"nlo": 2, "carry": 0, "known_polish": 0, "polish": 0, "J": 0, "bits": 128}.get(
            name, 1
        )
        if type(cfg[name]) is not int or cfg[name] < floor:
            raise ValueError(f"Expected an integer {name} >= {floor}")
    for name in ("feescale", "filter", "margin", "dz", "close_pairs", "polish_span"):
        if name not in cfg:
            continue
        x = cfg[name]
        if (
            type(x) not in (int, float)
            or not isfinite(x)
            or x < 0
            or (x == 0 and name in ("dz", "feescale"))
        ):
            raise ValueError(f"Invalid {name}")
    group = symmetry(start)
    bound = cfg.get("J", ceil(0.44 * max(cfg["li"], cfg["lr"]) + 7))
    if "keys" not in cfg and cfg["jmax"] > bound:
        raise ValueError("jmax exceeds the search grid J")
    if "keys" in cfg:
        if not isinstance(cfg["keys"], list):
            raise ValueError("Expected a list of count channels")
        seen = set()
        for pair in cfg["keys"]:
            if type(pair) is not list or len(pair) != 2 or any(type(i) is not int for i in pair):
                raise ValueError("A key must be a spin numerator and a sector")
            j, g = pair
            if (
                j < 0
                or j > bound * (group.den if group else 1)
                or not (group.channel(j, g) if group else g == 1)
                or tuple(pair) in seen
            ):
                raise ValueError(f"Invalid or duplicate count channel {pair}")
            seen.add(tuple(pair))
    if "targets" in cfg:
        if type(cfg["targets"]) is not list:
            raise ValueError("targets must be an array")
        seen = set()
        for target in cfg["targets"]:
            if type(target) is int:
                if not 0 <= target < len(start["known"]):
                    raise ValueError("Use spin, sector and rank for a promoted slot")
                marker = target
            else:
                marker = target_key(start, target)
                if marker[0] > bound * (group.den if group else 1):
                    raise ValueError("Target spin exceeds the search grid")
            if marker in seen:
                raise ValueError("Duplicate target")
            seen.add(marker)
    if cfg.get("current") and not group:
        raise ValueError("Separate current objectives require a line system")
    for name in ("delta_targets", "free_ids", "neighbor_spins", "global_orders"):
        if name not in cfg:
            continue
        vals = cfg[name]
        if not isinstance(vals, list) or any(
            type(i) is not int or (name != "neighbor_spins" and i < 0) for i in vals
        ):
            raise ValueError(f"Invalid {name}")
        if name == "free_ids" and any(t >= len(start["known"]) for t in vals):
            raise ValueError("free_ids must refer to seed slots")
        if name == "global_orders":
            if len(vals) != 2:
                raise ValueError("Provide two global orders")
        elif len(set(vals)) != len(vals):
            raise ValueError(f"Duplicate {name}")
