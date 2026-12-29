"""Verify the seven historical plans and audit their physical tables.

Uses only this independent checker, external plans and saved data. No solver
imports. Only compare the tables *after* the certificate chain passes.
"""

import argparse
import csv
import os
import sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from zipfile import BadZipFile

from logic import Empty, band, floor_at, frame, sector
from records import BULK, UNIT, exact, fingerprint, read, require
from verify import HERE, Source, audit, write_csv

PLANS = {
    "t2": ("T2derive", ("T2",)),
    "t3": ("T3derive", ("T3",)),
    "t4": ("T4derive", ("T4",)),
    "t5": ("T5derive", ("T5",)),
    "t3-five-lines": ("Xshort", ("T3",)),
    "t3-lines": ("XlineA", ("T3",)),
    "t45-pair": ("ZlineA", ("T4", "T5")),
}


def table(parent, name):
    with (parent / "results" / (name + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def printed(value, source, upper, what):
    """Check exact outward rounding to 28 significant decimal digits using integers."""
    z = F(source)
    if not value:
        require(z == 0, f"Unexpected nonzero {what}")
        return
    size = len(str(abs(value.numerator))) - len(str(value.denominator))
    if abs(value) < F(10) ** size:
        size -= 1
    step = F(10) ** (size - 27)
    gap = z - value if upper else value - z
    require(
        0 <= gap < step and z % step == 0,
        f"Rounding discrepancy for {what} at {source}",
    )


def traces(family, side):
    if family == "ordinary":
        return {1: "all"}
    if family == "so37":
        return {1: "1", 2: "L", 3: "M", 4: "N"}
    require(family == "zpair" and side in ("T4", "T5"), "Unknown reference family")
    return {1: "even"} | ({-1: "odd"} if side == "T4" else {3: "twisted"})


def physical(s, side):
    family, base, shorts = frame(s)
    require(not shorts, "Reference tables expect no separately resolved currents")
    den = UNIT[family]
    bulk = traces(family, side)
    left, right = band(s["known"][0])
    mandatory = defaultdict(list)
    gaps = {}
    # For higher spins the default floor is at least the spin. Include
    # one unmodified spin above the largest explicit floor or tracked rank.
    last = max([j for j, _ in base] + [r["j"] for r in s["known"]]) // den + 1
    for spin in range(last + 1):
        for g in bulk:
            key = (spin * den, g)
            gaps[key] = max(F(spin), floor_at(s, key, base) - right)
            if not spin:
                cut = s["cuts"][str(g)] if "cuts" in s else s["cut"]
                gaps[key] = max(gaps[key], exact(cut))
    for i, r in enumerate(s["known"][1:], 1):
        j, g = sector(r)
        if g not in bulk:
            continue
        lo, hi = band(r)
        l, h = max(lo - right, F(j, den)), hi - left
        if not r.get("stage"):
            a, b = map(exact, s["deltas"][i - 1])
            l, h = max(l, a), min(h, b)
        elif not j:
            cut = s["cuts"][str(g)] if "cuts" in s else s["cut"]
            l = max(l, exact(cut))
        mandatory[j, g].append((r, l, h))
    cells = {}
    for (j, g), entries in mandatory.items():
        lowers = [max(e[1] for e in entries[: i + 1]) for i in range(len(entries))]
        uppers = [min(e[2] for e in entries[i:]) for i in range(len(entries))]
        for i, (r, _, _) in enumerate(entries):
            a, b = lowers[i], uppers[i]
            require(a <= b, "Inconsistent rank enclosure")
            next_edge = lowers[i + 1] if i + 1 < len(lowers) else gaps[j, g]
            isolated = (i == 0 or uppers[i - 1] < a) and b < next_edge
            cells[r["name"]] = (
                str(F(j, den)),
                bulk[g],
                str(i + 1),
                str(r.get("stage", 0)),
                a,
                b,
                isolated,
            )
    # Greatest threshold at which neither explicit bands nor the
    # residual set can hide an unknown number of lower ranks.
    edge = min(gaps.values())
    while any(l < edge <= h for *_, l, h, _ in cells.values()):
        edge = min(l for *_, l, h, _ in cells.values() if l < edge <= h)
    total = sum(h < edge for *_, h, _ in cells.values())
    return cells, edge, total, min(gaps[0, g] for g in bulk)


def check_side(s, summary, expected):
    side = summary["side"]
    known, edge, count, scalar = physical(s, side)
    require(
        len(expected) == len(known) == int(summary["count"]), "Reference count mismatch"
    )
    stats = {"inputs": 0, "added": 0, "separated": 0, "matched": 0, "inside": 0}
    for row in expected:
        name = row["name"]
        j, g, rank, added, l, h, isolated = known.pop(name)
        require(
            (j, g, rank, added)
            == tuple(row[x] for x in ("J", "sector", "rank", "added")),
            f"Incorrect label or rank of {name}",
        )
        printed(l, row["lo"], False, name)
        printed(h, row["hi"], True, name)
        require(str(isolated) == row["separation"], f"Incorrect separation of {name}")
        ref = row["reference"]
        require(str(bool(ref)) == row["matched"], "Unmarked reference")
        inside = l <= F(ref) <= h if ref else ""
        require(str(inside) == row["inside"], f"Comparator mismatch at {name}")
        alt = row["previous"]
        require(
            str(l <= F(alt) <= h if alt else (False if ref else ""))
            == row["prior_inside"],
            f"Alternative comparison changed at {name}",
        )
        if added == "0":
            stats["inputs"] += 1
        else:
            stats["added"] += 1
            stats["separated"] += isolated
            stats["matched"] += bool(ref)
            stats["inside"] += bool(inside)
    for k, v in stats.items():
        require(v == int(summary[k]), f"Mismatch in {side} {k}")
    lo, hi = band(s["known"][0])
    printed(1 - 12 * hi, summary["c_lo"], False, "central charge lower")
    printed(1 - 12 * lo, summary["c_hi"], True, "central charge upper")
    printed(12 * (hi - lo), summary["c_span"], True, "central charge width")
    printed(edge, summary["clean_to"], False, "complete-spectrum cutoff")
    printed(scalar, summary["scalar_extra"], False, "residual scalar cutoff")
    require(int(summary["complete"]) == count, "Complete rank count mismatch")
    print(
        f"{side} matched {len(expected)} physical rows, {stats['separated']} separated new ranks.",
        flush=True,
    )


def history(source, state, reference, receipts, schedule):
    """Read the states again. Link each displayed number back to the verified hash."""
    for n, old in enumerate(reference):
        data = source.get(f"{n:02d}/new.json" if n else "start.json")
        expected = (
            receipts[n - 1]["output_sha256"] if n else receipts[0]["input_sha256"]
        )
        require(
            fingerprint(data) == old["state_digest"] == expected,
            "Unbound historical state",
        )
        require(
            old["status"] == "outer" and data["stage"] == n and int(old["round"]) == n,
            "Unexpected historical state",
        )
        if n:
            # Raw archive and solver receipt hash different serializations.
            # The latter expands two historical defaults. The new paired
            # plan names the ranks whose old integer offsets audit resolved.
            cfg = source.get(f"{n:02d}/config.json")
            require(
                fingerprint(cfg) == receipts[n - 1]["options_sha256"],
                "Original configuration digest mismatch",
            )
            explicit = schedule.get("common", {}) | schedule["rounds"][n - 1]
            if "targets" in explicit:
                cfg["targets"] = explicit["targets"]
            require(
                fingerprint(cfg) == fingerprint(explicit),
                "Historical search settings changed",
            )
            resolved = {"exact": True, "full": False} | cfg
            require(
                fingerprint(resolved) == old["options_sha256"],
                "Normalized configuration changed",
            )
        else:
            require(
                old["input_sha256"] == expected
                and old["witnesses"] == "0"
                and old["plan_sha256"] == receipts[0]["external_sha256"],
                "Unexpected starting state",
            )
        family, _, currents = frame(data)
        require(not currents, "Reference assumes no resolved currents")
        slots = [r["g"] for r in data["known"][1:]]
        bulk = sum(g in BULK[family] for g in slots)
        require(
            (int(old["slots"]), int(old["bulk_slots"]), int(old["defect_slots"]))
            == (len(slots), bulk, len(slots) - bulk),
            "Physical and defect counts differ",
        )
        if family == "zpair":
            for side, column in (("T4", "parent_slots"), ("T5", "gauged_slots")):
                trace = traces(family, side)
                require(
                    int(old[column]) == sum(g in trace for g in slots),
                    "Paired counts differ",
                )
        lo, hi = band(data["known"][0])
        printed(1 - 12 * hi, old["c_min"], False, "round charge lower")
        printed(1 - 12 * lo, old["c_max"], True, "round charge upper")
        printed(12 * (hi - lo), old["width"], True, "round charge width")
    require(
        fingerprint(state) == reference[-1]["state_digest"], "Final reference changed"
    )


def partner_misses(root, levels):
    fields = ("J", "sector", "rank")

    def key(r):
        return tuple(r[k] for k in fields)

    missing = {
        key(r): r
        for r in levels
        if r["side"] == "T5" and r["added"] != "0" and r["inside"] == "False"
    }
    parent = {key(r): r for r in levels if r["side"] == "T4"}
    for row in table(root, "partner_misses"):
        r = missing.pop(key(row))
        for k in row.keys() - {"shared_T4", "shared_fit"}:
            require(r[k] == row[k], "Mismatch in the T5 comparison table")
        if r["sector"] == "even":
            p = parent[key(r)]
            require(
                (row["shared_T4"], row["shared_fit"], row["lo"], row["hi"])
                == (p["reference"], p["ref_run"], p["lo"], p["hi"]),
                "Shared interval mismatch",
            )
        else:
            require(
                not row["shared_T4"] and not row["shared_fit"],
                "Unexpected partner reference",
            )
    require(not missing, "Omitted T5 comparison")


def match_tables(root, plan, state, schedule, receipts, source):
    tag, expected_sides = PLANS[plan]
    reference = [r for r in table(root, "replay") if r["plan"] == plan]
    require(len(reference) == len(receipts) + 1, "Reference schedule length changed")
    history(source, state, reference, receipts, schedule)
    for n, row in enumerate(receipts, 1):
        old = reference[n]
        require(
            (
                old["round"],
                old["input_sha256"],
                old["proved_sha256"],
                old["state_digest"],
                old["witnesses"],
                old["plan_sha256"],
            )
            == (
                str(n),
                row["input_sha256"],
                row["proved_sha256"],
                row["output_sha256"],
                str(row["inequalities"]),
                row["external_sha256"],
            ),
            "Historical evidence changed",
        )
    require(
        receipts[-1]["output_sha256"] == fingerprint(state),
        "State changed after verification",
    )
    summary = [r for r in table(root, "summary") if r["run"] == tag]
    levels = [r for r in table(root, "levels") if r["run"] == tag]
    require(
        sorted(r["side"] for r in summary) == list(expected_sides)
        and {r["side"] for r in levels} == set(expected_sides),
        "Unexpected physical trace",
    )
    options = schedule.get("common", {}) | schedule["rounds"][-1]
    for side in summary:
        require(
            (int(side["stage"]), int(side["li"]), int(side["lr"]))
            == (state["stage"], options["li"], options["lr"]),
            "Final orders changed",
        )
        check_side(state, side, [r for r in levels if r["side"] == side["side"]])
    if plan == "t45-pair":
        partner_misses(root, levels)
    return len(levels)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("output", type=Path, help="Fresh directory for receipts")
    p.add_argument("--plans", nargs="+", choices=list(PLANS), default=list(PLANS))
    p.add_argument("--bits", type=int, default=832)
    p.add_argument(
        "--workers", type=int, default=int(os.getenv("SLURM_CPUS_PER_TASK", "1"))
    )
    a = p.parse_args()
    require(
        a.workers <= int(os.getenv("SLURM_CPUS_PER_TASK", a.workers)),
        "Workers exceed allocation",
    )
    require(len(set(a.plans)) == len(a.plans), "Duplicate plans")
    a.output.mkdir(parents=True, exist_ok=False)
    combined = []
    physical_rows = 0
    for plan in a.plans:
        tag = PLANS[plan][0]
        schedule = read(HERE.parent / "examples" / (plan + ".json"))
        source = Source(a.archive, tag)
        try:
            rows, detail = audit(
                source, schedule, workers=a.workers, bits=a.bits, case=tag
            )
            state = source.get("final.json")
            physical_rows += match_tables(
                HERE.parent, plan, state, schedule, rows, source
            )
        finally:
            source.close()
        write_csv(a.output / (plan + ".csv"), rows)
        write_csv(a.output / (plan + "-details.csv"), detail)
        combined.extend(rows)
    write_csv(a.output / "rounds.csv", combined)
    print(
        f"Checked {len(combined)} rounds, {sum(r['inequalities'] for r in combined)} "
        f"inequalities, {physical_rows} physical rows."
    )


if __name__ == "__main__":
    try:
        main()
    except (
        OSError,
        Empty,
        BadZipFile,
        ArithmeticError,
        KeyError,
        IndexError,
        TypeError,
        ValueError,
    ) as error:
        print(f"UNVERIFIED. {error}", file=sys.stderr)
        sys.exit(1)
