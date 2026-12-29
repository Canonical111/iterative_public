"""Compare a full, freshly verified export with the original physical table.

This is a regression check on saved tables, separate from arithmetic replay.
Use "imb verify ... --export DIR" first. A new optimizer can legitimately
produce a different state. Such a run does not reproduce the saved snapshot.
"""

import argparse
import csv
from collections import defaultdict
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "results"
PLANS = {
    "t2": "T2derive",
    "t3": "T3derive",
    "t4": "T4derive",
    "t5": "T5derive",
    "t3-five-lines": "Xshort",
    "t3-lines": "XlineA",
    "t45-pair": "ZlineA",
}


def rows(p):
    with Path(p).open(newline="") as f:
        return list(csv.DictReader(f))


def check(ok, label):
    if not ok:
        raise ValueError(f"Reference mismatch in {label}")


def rounded(x, upper=False):
    with localcontext() as ctx:
        ctx.prec = 28
        ctx.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        return str(Decimal(x.numerator) / x.denominator)


def compare(plan, path):
    tag = PLANS[plan]
    states = rows(path / "rounds.csv")
    expected = [r for r in rows(ROOT / "replay.csv") if r["plan"] == plan]
    check(len(states) == len(expected) > 0, "number of rounds")
    for actual, record in zip(states, expected, strict=True):
        for field in (
            "round",
            "status",
            "state_digest",
            "proved_sha256",
            "input_sha256",
            "witnesses",
            "c_min",
            "c_max",
            "width",
            "plan_sha256",
            "options_sha256",
            "bulk_slots",
            "defect_slots",
            "parent_slots",
            "gauged_slots",
        ):
            check(actual[field] == record[field], f"{plan} round {record['round']} {field}")
    spectrum = rows(path / "spectrum.csv")
    sectors = {"0": "all"}
    if plan == "t45-pair":
        sectors = {"1": "even", "-1": "odd", "3": "twisted"}
    elif plan in ("t3-lines", "t3-five-lines"):
        sectors = {"1": "1", "2": "L", "3": "M", "4": "N"}
    check(
        sum(s["role"] == "defect" for s in spectrum) == int(states[-1]["defect_slots"]),
        "defect slots",
    )
    check(len(spectrum) == int(states[-1]["slots"]) + 1, "spectrum size")
    reference = rows(ROOT / "levels.csv")
    sides = [r for r in rows(ROOT / "summary.csv") if r["run"] == tag]
    check(len(sides) == (2 if plan == "t45-pair" else 1), "table selection")
    for line in sides:
        side = line["side"]
        keep = {"bulk", "shared", "parent" if side == "T4" else "gauged"}
        groups = defaultdict(list)
        for row in spectrum:
            if row["role"] in keep:
                groups[row["spin"], row["sector"]].append(row)
        bands = {}
        for group in groups.values():
            group.sort(key=lambda x: int(x["rank"]))
            for i, row in enumerate(group):
                # The comparison table also intersects each level with
                # the bounds implied by increasing rank in its channel.
                a = max(Q(r["lower"]) for r in group[: i + 1])
                b = min(Q(r["upper"]) for r in group[i:])
                check(a <= b and int(row["rank"]) == i + 1, row["name"])
                bands[row["name"]] = (row, a, b)
        selected = [r for r in reference if r["run"] == tag and r["side"] == side]
        check(len(bands) == len(selected) == int(line["count"]), f"{side} physical count")
        check({r["name"] for r in selected} == set(bands), f"{side} names")
        totals = {"inputs": 0, "added": 0, "separated": 0, "matched": 0, "inside": 0}
        for item in selected:
            name = item["name"]
            row, a, b = bands[name]
            check(
                row["spin"] == item["J"]
                and sectors[row["sector"]] == item["sector"]
                and row["rank"] == item["rank"]
                and row["stage"] == item["added"],
                name,
            )
            # All comparison endpoints were rounded out to 28 significant figures.
            check(
                rounded(a) == item["lo"] and rounded(b, True) == item["hi"],
                f"{side} endpoints {name}",
            )
            check(str(bool(item["reference"])) == item["matched"], f"{side} match status {name}")
            if item["reference"]:
                hit = a <= Q(item["reference"]) <= b
                check(str(hit) == item["inside"], f"{side} reference {name}")
            if item["added"] == "0":
                totals["inputs"] += 1
            else:
                totals["added"] += 1
                totals["separated"] += item["separation"] == "True"
                totals["matched"] += bool(item["reference"])
                totals["inside"] += item["inside"] == "True"
        for key, value in totals.items():
            check(value == int(line[key]), f"{side} {key}")
        for a, b in (("c_lo", "c_min"), ("c_hi", "c_max")):
            check(Q(line[a]) == Q(states[-1][b]), f"{side} {a}")
        print(
            f"{plan} {side} matched {len(selected)} physical rows and {len(states) - 1} recorded rounds"
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("plan", choices=PLANS)
    ap.add_argument("export", type=Path)
    args = ap.parse_args()
    compare(args.plan, args.export)
