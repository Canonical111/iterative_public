"""Independent replay of iterative torus bounds. Requires a trusted external plan."""

import argparse
import csv
import hashlib
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import BadZipFile, ZipFile

from logic import Empty, exclusion, initial, proof_batch, sector, transition
from records import (
    UNIT,
    Unverified,
    decode,
    encode,
    exact,
    fingerprint,
    header,
    integer,
    read,
    require,
)

HERE = Path(__file__).resolve().parent
EXE = HERE / "torus-ineq"
ENGINE = (
    "check.cpp",
    "characters.hpp",
    "continuum.hpp",
    "interval.hpp",
    "tail.hpp",
    "logic.py",
    "records.py",
    "verify.py",
)


def checksum(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def worker(base, pairs):
    text = "\n".join([base, str(len(pairs))] + [encode(r) for _, r in pairs]) + "\n"
    call = subprocess.run(
        [str(EXE)], input=text, capture_output=True, text=True, check=False
    )
    replies = call.stdout.splitlines()
    if call.returncode or len(replies) != len(pairs):
        failed = next((s for s in replies if s.startswith("FAIL ")), "")
        if failed:
            idx = int(failed.split()[1])
            raise Unverified(
                f"Inequality {pairs[idx][0] + 1}. {failed.split(' ', 2)[2]}"
            )
        raise Unverified(
            f"Arithmetic worker failed ({call.returncode}) {call.stderr.strip()[:240]}"
        )
    out = []
    for i, (key, item) in enumerate(pairs):
        fields = replies[i].split()
        require(
            len(fields) == 9 and fields[0] == "OK" and int(fields[1]) == i,
            "Bad arithmetic worker output",
        )
        w = item["witness"]
        out.append(
            {
                "number": key + 1,
                "kind": w["kind"],
                "sign": w["sgn"],
                "key": str(w["key"]),
                "sha256": fingerprint(item),
                "slack_estimate": fields[2],
                "tail": int(fields[3]),
                "models": int(fields[4]),
                "chords": int(fields[5]),
                "long_channels": int(fields[6]),
                "short_channels": int(fields[7]),
                "seconds": fields[8],
            }
        )
    return out


def prove(s, batch, orders, workers, bits):
    proof_batch(s, batch, orders)
    base = header(s, bits)
    items = list(enumerate(batch["certs"]))
    if not items:
        return []
    n = min(workers, len(items))
    with ThreadPoolExecutor(max_workers=n) as group:
        calls = [group.submit(worker, base, items[p::n]) for p in range(n)]
        answer = [record for call in calls for record in call.result()]
    answer.sort(key=lambda r: r["number"])
    require(
        [r["number"] for r in answer] == list(range(1, len(items) + 1)),
        "Missing result",
    )
    return answer


class Source:
    def __init__(self, path, case=None):
        self.path = Path(path)
        self.zip = None
        if case:
            require(case.isascii() and case.isalnum(), "Invalid case name")
            self.prefix = f"T2_T5/proofs/{case}/"
            self.zip = ZipFile(self.path)
            require(
                len(set(self.zip.namelist())) == len(self.zip.namelist()),
                "Duplicate ZIP name",
            )
        else:
            require(self.path.is_dir(), "Expected a run directory")

    def close(self):
        if self.zip:
            self.zip.close()

    def has(self, name):
        if self.zip:
            return (self.prefix + name) in self.zip.NameToInfo
        return (self.path / name).is_file()

    def get(self, name):
        if self.zip:
            return decode(self.zip.read(self.prefix + name))
        return read(self.path / name)

    def directories(self):
        if self.zip:
            names = {
                n.removeprefix(self.prefix).split("/")[0]
                for n in self.zip.namelist()
                if n.startswith(self.prefix)
            }
        else:
            names = {p.name for p in self.path.iterdir() if p.is_dir()}
        return {name for name in names if name.isdecimal()}


def resolve(state, ids):
    """Translate the external rank names in the later paired schedule."""
    labels = [sector(x) for x in state["known"]]
    selected = []
    for target in ids:
        if type(target) is int:
            k = target
        else:
            require(
                type(target) is dict and set(target) == {"sector", "spin", "rank"},
                "Need a spin, sector and rank",
            )
            g = integer(target["sector"])
            r = integer(target["rank"])
            spin = exact(target["spin"]) * UNIT[state.get("family", "ordinary")]
            matches = [i for i, ch in enumerate(labels) if i and ch == (spin, g)]
            require(0 < r <= len(matches), "Unavailable rank")
            k = matches[r - 1]
        require(0 <= k < len(labels) and k not in selected, "Improper slot index")
        selected.append(k)
    return selected


def settings(plan, idx):
    return plan.get("common", {}) | plan["rounds"][idx - 1]


def controls(plan, embedded, source, idx, state):
    root = f"{idx:02d}/"
    cfg = source.get(root + "config.json")
    directive = settings(plan, idx)
    # The legacy line plans omitted the closure flag. This default is
    # frozen here and independent of any optimizer installation.
    # Before 0.2 neither optional acceleration was available.
    actual = {"li": 13, "lr": 9, "exact": True, "hybrid_repair": False,
              "reuse_basis": False} | cfg
    for sch in [plan, embedded] if embedded is not None else [plan]:
        for key, value in settings(sch, idx).items():
            if key == "targets":
                expected = resolve(state, value)
                require(
                    expected == resolve(state, cfg[key]),
                    "Unexpected displacement targets",
                )
                if source.has(root + "targets.json"):
                    require(
                        fingerprint(expected)
                        == fingerprint(source.get(root + "targets.json")),
                        "Historical target positions differ",
                    )
            else:
                require(
                    key in actual and fingerprint(value) == fingerprint(actual[key]),
                    f"Configuration changed at {key}",
                )
    li = integer(directive.get("li", 13))
    lr = integer(directive.get("lr", 9))
    flag = directive.get("exact", True)
    require(
        li == integer(actual["li"])
        and lr == integer(actual["lr"])
        and 1 <= li <= 128
        and 1 <= lr <= 128,
        "Orders out of scope",
    )
    require(type(flag) is bool and actual["exact"] is flag, "Wrong promotion policy")
    return (li, lr), flag, cfg


def write_csv(file, rows):
    require(file is not None and rows, "No rows to export")
    path = Path(file)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def audit(source, plan, *, workers, bits, prefix=None, case="run", progress=print):
    require(
        type(workers) is int
        and workers >= 1
        and type(bits) is int
        and 192 <= bits <= 4096,
        "Invalid worker count or precision",
    )
    require(
        type(plan) is dict
        and set(plan) <= {"problem", "rounds", "common"}
        and type(plan["rounds"]) is list
        and plan["rounds"],
        "Invalid external plan",
    )
    total = len(plan["rounds"])
    terminal = (
        source.get("contradiction.json")
        if prefix is None and source.has("contradiction.json")
        else None
    )
    stop = total if prefix is None else integer(prefix)
    if terminal is not None:
        stop = integer(terminal["round"])
        require(not source.has("final.json"), "Ambiguous terminal result")
    require(1 <= stop <= total, "Uncovered plan prefix")
    actual = source.directories()
    steps = {f"{i:02d}" for i in range(1, stop + 1)}
    require(
        steps == actual if prefix is None else steps <= actual,
        "Missing or unexpected rounds",
    )
    state = source.get("start.json")
    initial(state, plan["problem"])
    embedded = source.get("plan.json") if source.has("plan.json") else None
    if embedded is not None:
        initial(state, embedded["problem"])
        require(len(embedded["rounds"]) >= stop, "Recorded plan ends too early")
    version = fingerprint({file: checksum(HERE / file) for file in ENGINE})
    package = checksum(EXE)
    results = []
    trace = []
    progress(
        f"{case} verifying {stop}/{total} rounds with {workers} workers at {bits} bits",
        flush=True,
    )
    for n in range(1, stop + 1):
        now = time.monotonic()
        location = f"{n:02d}/"
        settings_, closed, cfg = controls(plan, embedded, source, n, state)
        if source.has(location + "state.json"):
            require(
                fingerprint(source.get(location + "state.json")) == fingerprint(state),
                "Wrong stored input",
            )
        batch = source.get(location + "proved.json")
        try:
            proofs = prove(state, batch, settings_, workers, bits)
            status = "certified"
            if n == stop and terminal is not None:
                require(
                    set(terminal) == {"input", "proved", "reason", "round"}
                    and terminal["input"] == fingerprint(state)
                    and terminal["proved"] == fingerprint(batch)
                    and not source.has(location + "new.json"),
                    "Unbound contradiction",
                )
                # The historical prose is not evidence. Re-derive the incompatibility.
                reason = exclusion(state, batch["certs"])
                progress("Independent contradiction:", reason, flush=True)
                next_state = None
                status = "contradiction"
            else:
                next_state = source.get(location + "new.json")
                transition(state, next_state, batch["certs"], closed)
        except (Unverified, Empty) as exc:
            raise Unverified(f"{case} round {n} could not be certified. {exc}") from exc
        trace.extend(dict(case=case, round=n, **r) for r in proofs)
        digest = fingerprint(next_state) if next_state is not None else ""
        row = {
            "case": case,
            "round": n,
            "status": status,
            "inequalities": len(proofs),
            "bits": bits,
            "largest_tail": max((p["tail"] for p in proofs), default=0),
            "long_domains": sum(p["long_channels"] for p in proofs),
            "short_domains": sum(p["short_channels"] for p in proofs),
            "models": sum(p["models"] for p in proofs),
            "chords": sum(p["chords"] for p in proofs),
            "input_sha256": fingerprint(state),
            "proved_sha256": fingerprint(batch),
            "output_sha256": digest,
            "options_sha256": fingerprint(cfg),
            "external_sha256": fingerprint(plan),
            "checker_sha256": version,
            "worker_sha256": package,
        }
        results.append(row)
        progress(
            f"  {case} {n}/{stop} {len(proofs)} inequalities, {status}, "
            f"{time.monotonic() - now:.2f} s",
            flush=True,
        )
        state = next_state
    if prefix is None and terminal is None:
        require(
            fingerprint(state) == fingerprint(source.get("final.json")),
            "Wrong final state",
        )
    return results, trace


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    a = ap.add_mutually_exclusive_group(required=True)
    a.add_argument(
        "--run", type=Path, help="Directory with the initial state and numbered rounds"
    )
    a.add_argument(
        "--archive",
        type=Path,
        help="Local T2_T5.zip containing the original proof records",
    )
    ap.add_argument("--case", help="Archive case name such as XlineA")
    ap.add_argument(
        "--plan",
        type=Path,
        required=True,
        help="External physical hypotheses and schedule",
    )
    ap.add_argument(
        "--through",
        type=int,
        help="Verify only this completed prefix, ignore later files",
    )
    ap.add_argument("--bits", type=int, default=832)
    ap.add_argument(
        "--workers", type=int, default=int(os.getenv("SLURM_CPUS_PER_TASK", "1"))
    )
    ap.add_argument(
        "--receipt", type=Path, help="New CSV with one entry per certified round"
    )
    ap.add_argument(
        "--details", type=Path, help="New CSV with per-inequality diagnostics"
    )
    arg = ap.parse_args()
    if bool(arg.archive) != bool(arg.case):
        ap.error("Use --case with --archive only")
    if arg.workers > int(os.getenv("SLURM_CPUS_PER_TASK", arg.workers)):
        ap.error("Workers exceed the Slurm allocation")
    if arg.details is not None and arg.receipt == arg.details:
        ap.error("Use different CSV files")
    try:
        for p in [arg.details, arg.receipt]:
            if p is not None:
                require(not p.exists(), f"Refusing to replace {p}")
        source = Source(arg.run or arg.archive, arg.case)
        try:
            rows, details = audit(
                source,
                read(arg.plan),
                workers=arg.workers,
                bits=arg.bits,
                prefix=arg.through,
                case=arg.case or "run",
            )
        finally:
            source.close()
        if arg.details and details:
            write_csv(arg.details, details)
        if arg.receipt:
            write_csv(arg.receipt, rows)
        print(
            f"Verified {len(details)} inequalities. "
            + (
                "Prefix only."
                if arg.through is not None
                else "Conditional exclusion."
                if rows[-1]["status"] == "contradiction"
                else "Conditional outer intervals justified."
            )
        )
        return 0
    except (
        OSError,
        ArithmeticError,
        KeyError,
        IndexError,
        TypeError,
        ValueError,
        Empty,
        BadZipFile,
    ) as exc:
        print(f"UNVERIFIED. {type(exc).__name__} {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
