"""Command line interface for the iterative modular bootstrap."""

import argparse
import os
import sys
from fractions import Fraction
from pathlib import Path

from . import __version__
from .api import run, verify
from .common import read


def main():
    parser = argparse.ArgumentParser(prog="imb", description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    tasks = parser.add_subparsers(dest="command", required=True)
    search = tasks.add_parser("run", help="Search and verify a new run")
    search.add_argument("plan")
    search.add_argument("output", help="New output directory")
    search.add_argument(
        "--from-run", help="Import a verified prefix of this run into the fresh output directory"
    )
    search.add_argument(
        "--after", type=int, help="Number of completed rounds to reuse with --from-run"
    )
    search.add_argument("--through", type=int, help="Stop after this many rounds")
    replay = tasks.add_parser("verify", help="Replay a recorded run without solving any LPs")
    replay.add_argument("folder")
    replay.add_argument(
        "--through",
        type=int,
        help="Check completed rounds through N, ignoring later rounds and final.json",
    )
    replay.add_argument(
        "--export", help="Write display tables from verified data to a fresh directory"
    )
    replay.add_argument("--expect-rounds", type=int, help="Require exactly this many rounds")
    replay.add_argument("--receipt", help="New CSV for hashes and arithmetic replay results")
    replay.add_argument("--against", help="Require the stated plan or its recorded prefix")
    for cmd in (search, replay):
        cmd.add_argument("--bits", type=int, default=704)
    args = parser.parse_args()
    for k in [
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ]:
        os.environ[k] = "1"
    try:
        if args.command == "run":
            plan = read(args.plan)
            rows = run(
                plan,
                args.output,
                through=args.through,
                bits=args.bits,
                from_run=args.from_run,
                after=args.after,
            )
            compared = "searched from the supplied plan"
        else:
            plan = read(Path(args.folder) / "plan.json")
            compared = (
                "compared with " + args.against
                if args.against
                else "stored assumptions only, no external plan supplied"
            )
            rows = verify(
                args.folder,
                against=args.against,
                bits=args.bits,
                receipt=args.receipt,
                expect_rounds=args.expect_rounds,
                through=args.through,
                export=args.export,
            )
        requested = (
            len(read(args.against)["rounds"])
            if args.command == "verify" and args.against
            else len(plan["rounds"])
        )
    except (
        IndexError,
        RuntimeError,
        KeyError,
        OSError,
        ArithmeticError,
        ValueError,
        AssertionError,
        TypeError,
    ) as e:
        print(f"No result verified. {type(e).__name__} {e}", file=sys.stderr)
        return 1
    p = plan["problem"]
    c, r = Fraction(p["c"]), Fraction(p["dc"])
    print(
        f"{p.get('family', 'ordinary')} torus, c in [{c - r}, {c + r}], {len(p['centers'])} scalar bands, cutoff {p.get('cuts', p['cut'])}"
    )
    print(f"Replayed {len(rows) - 1} of {requested} rounds at {rows[0]['bits']} bits, {compared}.")
    if args.command == "verify" and args.through is not None:
        print("Prefix verification only. Later rounds and final.json were ignored.")
    for x in rows:
        if x["status"] == "contradiction":
            print(f"Conditional exclusion in round {x['round']}. {x['reason']}")
            return 0
        count = f"{x['bulk_slots']} bulk"
        if x["parent_slots"] != "":
            count += f" ({x['parent_slots']} parent, {x['gauged_slots']} gauged)"
        print(
            f"{x['round']:3}   c in [{x['c_min']}, {x['c_max']}]   {count}, {x['defect_slots']} defect   {x['witnesses']} inequalities"
        )
    print("All intervals are conditional outer bounds.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
