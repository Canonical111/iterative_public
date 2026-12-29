"""Copy a reference run from a local T2_T5.zip into the package format.

This checks file identity only. Use imb verify on the result for arithmetic replay.
No code from the archive is extracted or executed.
"""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from compare import PLANS, ROOT, check, rows


def digest(obj):
    canonical = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256(canonical.encode()).hexdigest()


def copy_records(archive, name, target):
    records = [x for x in rows(ROOT / "replay.csv") if x["plan"] == name]
    plan = ROOT.parent / "examples" / (name + ".json")
    description = json.loads(plan.read_bytes())
    check(len(records) == 1 + len(description["rounds"]), name)
    prefix = "T2_T5/proofs/" + PLANS[name] + "/"
    if target.exists():
        raise FileExistsError(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(archive) as z, TemporaryDirectory(dir=target.parent) as tmp:
        folder = Path(tmp) / "records"
        folder.mkdir()
        (folder / "plan.json").write_bytes(plan.read_bytes())

        def copy(path, expected):
            buf = z.read(prefix + path)
            check(digest(json.loads(buf)) == expected, path)
            (folder / path).write_bytes(buf)

        copy("start.json", records[0]["state_digest"])
        for n, record in enumerate(records):
            check(record["round"] == str(n), "round number")
            check(digest(description) == record["plan_sha256"], "plan")
            if n == 0:
                continue
            step = f"{n:02d}/"
            (folder / step).mkdir()
            copy(step + "proved.json", record["proved_sha256"])
            copy(step + "new.json", record["state_digest"])
            cfg = json.loads(z.read(prefix + step + "config.json"))
            if name == "t45-pair" and n >= 11:
                # Keep the recorded positions alongside rank selectors. Replay
                # resolves each selector and checks its historical position.
                old = cfg["targets"]
                check(digest(old) == digest([0, 1, 2, 74, 95, 124]), step + "targets")
                (folder / step / "targets.json").write_text(json.dumps(old))
                cfg["targets"] = description["rounds"][n - 1]["targets"]
            settings = description.get("common", {}) | description["rounds"][n - 1]
            check(digest(cfg) == digest(settings), step + "original options")
            # Original line runs left these two settings implicit. Freeze their
            # recorded interpretation even if future search defaults change.
            cfg = {"exact": True, "full": False} | cfg
            check(digest(cfg) == record["options_sha256"], step + "config")
            (folder / step / "config.json").write_text(json.dumps(cfg))
        copy("final.json", records[-1]["state_digest"])
        folder.rename(target)
    print(f"Imported {len(records) - 1} rounds for {name}. Arithmetic replay is still required.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive", type=Path)
    ap.add_argument("plan", choices=PLANS)
    ap.add_argument("target", type=Path)
    args = ap.parse_args()
    copy_records(args.archive, args.plan, args.target)
