"""Small arithmetic replay and state-transition tests. Run on a CPU allocation."""

import csv
import json
import shutil
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from iterative_modular_bootstrap import run, verify
from iterative_modular_bootstrap.api import ReplayError
from iterative_modular_bootstrap.common import floor, has_cur, read, vac
from iterative_modular_bootstrap.spec import initial, validate_plan
from iterative_modular_bootstrap.update import directed

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
RECORD = EXAMPLES / "recorded"
PLAN = EXAMPLES / "t2.json"


class Inputs(TestCase):
    def test_plans(self):
        for file in EXAMPLES.glob("*.json"):
            s, cfg = validate_plan(read(file))
            self.assertGreater(len(cfg), 0)
            self.assertEqual(s["stage"], 0)
            self.assertEqual(len(s["known"]) - 1, len(s["deltas"]))

    def test_initial_box(self):
        s = initial(read(PLAN)["problem"])
        self.assertEqual(s, read(RECORD / "start.json"))
        self.assertEqual(len(s["deltas"]), 13)
        self.assertEqual(vac(s), ((1 - Q("1.149")) / 12, (1 - Q("1.147")) / 12))
        self.assertTrue(has_cur(s, 1, 1))
        self.assertEqual(floor(s, 1, 1), 1 + vac(s)[0])
        self.assertEqual(floor(s, 0, 1), 2 + vac(s)[0])

    def test_labels(self):
        for family, g, den in [
            ("ordinary", 1, 1),
            ("z2", -1, 2),
            ("pf5", 2, 5),
            ("so37", 4, 9),
            ("zpair", 3, 2),
        ]:
            p = dict(
                c="1.2", dc=".001", family=family, centers=[".12"], dd=".001", cut=".2", charges=[g]
            )
            if family == "zpair":
                p["cuts"] = {"3": ".2"}
            s = initial(p)
            self.assertEqual(s["known"][1]["g"], g)
            self.assertEqual(floor(s, den, g), 1 + vac(s)[0])
            if family == "zpair":
                self.assertEqual(floor(s, 0, -1), vac(s)[0])

    def test_invalid(self):
        p = read(PLAN)["problem"]
        for bad in [
            {"c": 1.1},
            {"dc": "0"},
            {"cut": "0.5"},
            {"centers": [".1", ".1"]},
            {"family": "typo"},
            {"cuts": {"1": ".1"}},
            {"cutoff": "2"},
        ]:
            with self.assertRaises(ValueError):
                initial(p | bad)

    def test_integer_direction(self):
        self.assertEqual(directed({"sgn": -1}, "-2.01"), 3)
        self.assertEqual(directed({"sgn": 1}, "2.99"), 2)


class Replay(TestCase):
    def test_verified(self):
        out = verify(RECORD, against=PLAN)
        self.assertEqual(len(out), 3)
        self.assertEqual(out[-1]["c_min"], "1.148035882727855133464117814")
        self.assertEqual(out[-1]["c_max"], "1.148168039417169831010588067")
        self.assertEqual(out[-1]["bulk_slots"], 31)
        self.assertEqual(sum(r["witnesses"] for r in out), 82)
        self.assertLess(Q(out[-1]["width"]), Q(out[0]["width"]))
        self.assertTrue(all(row["witnesses"] for row in out[1:]))

    def test_prior_search_options(self):
        plan = read(PLAN)
        plan["common"].update(hybrid_repair=False, reuse_basis=False)
        self.assertEqual(len(verify(RECORD, against=plan, through=1)), 2)
        for key in ("hybrid_repair", "reuse_basis"):
            with self.subTest(key=key), self.assertRaisesRegex(ReplayError, key):
                verify(RECORD, against=dict(plan, common=plan["common"] | {key: True}), through=1)
        plan["rounds"][1].update(targets=[0], keys=[], moments=False)
        with TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            out = run(plan, root, from_run=RECORD, after=1, through=2)
            self.assertEqual(out, verify(root, against=plan))
            self.assertEqual(read(root / "02/search.json")["neutral"], "disabled")

    def test_wrong_plan(self):
        with self.assertRaises(ReplayError):
            verify(RECORD, against=EXAMPLES / "t3.json")

    def test_tampering(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp) / "data"
            shutil.copytree(RECORD, root)
            p = root / "01/proved.json"
            data = read(p)
            data["certs"][0]["upper"] = "4.5"  # same integer floor as the real bound
            p.write_text(json.dumps(data))
            with self.assertRaisesRegex(ReplayError, "Upper bound"):
                verify(root)
        with TemporaryDirectory() as tmp:
            root = Path(tmp) / "data"
            shutil.copytree(RECORD, root)
            p = root / "01/new.json"
            data = read(p)
            data["known"][0]["hi"] = "0"
            p.write_text(json.dumps(data))
            with self.assertRaises(ReplayError):
                verify(root)

    def test_search(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            rows = run(PLAN, root, through=1)
            self.assertGreaterEqual(rows[-1]["witnesses"], 22)
            env = read(root / "01/search.json")
            self.assertEqual(env["neutral"], "ready")
            self.assertTrue(env["highspy_version"])
            self.assertEqual(len(env["source_sha256"]), 64)
            with (root / "01/sampled.csv").open() as f:
                lp = list(csv.DictReader(f))
            self.assertTrue({"neutral", "count"}.issubset({r["start"] for r in lp}))
            self.assertTrue(all("retry_reason" in r for r in lp))
            with (root / "01/attempts.csv").open() as f:
                checks = list(csv.DictReader(f))
            self.assertTrue(checks)
            for trial in checks:
                self.assertEqual(len(trial["repair_route"].split()), int(trial["trials"]))
            self.assertEqual(rows, verify(root, against=PLAN))
            self.assertTrue((root / "spectrum.csv").is_file())
            with self.assertRaises(FileExistsError):
                run(PLAN, root, through=1)
