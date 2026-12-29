"""Negative tests for input parsing, rank provenance and replay metadata."""

import csv
from copy import deepcopy
from pathlib import Path
from pickle import dumps, loads
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase

from flint import ctx

from iterative_modular_bootstrap import verify
from iterative_modular_bootstrap.api import ReplayError
from iterative_modular_bootstrap.common import digest, read
from iterative_modular_bootstrap.grow import _annotate, _record
from iterative_modular_bootstrap.moments import frame
from iterative_modular_bootstrap.spec import initial, validate_plan
from iterative_modular_bootstrap.zproof import matrices

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
RECORD = EXAMPLES / "recorded"
PLAN = EXAMPLES / "t2.json"


class Validation(TestCase):
    def test_json(self):
        with TemporaryDirectory() as tmp:
            file = Path(tmp) / "value.json"
            for text in ('{"a":1,"a":2}', '{"a":NaN}', "[Infinity]", "[1e9999]"):
                file.write_text(text)
                with self.assertRaises(ValueError):
                    read(file)

    def test_keys(self):
        for opts in (
            {"steps": 0},
            {"keys": [[-1, 1]]},
            {"keys": [[1, 2]]},
            {"keys": [[1, 1], [1, 1]]},
            {"keys": [[True, 1]]},
            {"keys": [[40, 1]], "J": 5},
            {"jmax": 0, "targets": [-1]},
            {"global_orders": [1]},
            {"targets": [1, 1]},
            {"delta_targets": [-1]},
            {"move": 0},
        ):
            p = read(PLAN)
            p["rounds"] = [opts]
            with self.subTest(opts=opts), self.assertRaises(ValueError):
                validate_plan(p)

    def test_rank_provenance(self):
        s = initial(read(PLAN)["problem"])
        for state in (s, deepcopy(s), loads(dumps(s))):
            self.assertGreater(frame(state, (1, 2))[1], 0)
        bad = deepcopy(s)
        bad["known"][1], bad["known"][2] = bad["known"][2], bad["known"][1]
        unranked = deepcopy(s)
        unranked["unranked"] = True
        other = initial(read(EXAMPLES / "t3-lines.json")["problem"])
        for state, pair in (
            (dict(s), [1, 2]),
            (bad, [1, 2]),
            (s, [2, 1]),
            (unranked, [1, 2]),
            (other, [1, 2]),
            (s, [1, 1]),
        ):
            with self.assertRaises(ValueError):
                frame(state, pair)

    def test_matrix_tail_cap(self):
        saved = ctx.prec
        try:
            ctx.prec = 704
            for fam in ("pf5", "so37", "z2", "zpair"):
                with self.subTest(fam=fam):
                    primary = matrices(704, False, fam)
                    alternate = matrices(704, True, fam)
                    self.assertEqual(primary.keys(), alternate.keys())
                    self.assertTrue(all((v - alternate[k]).contains(0) for k, v in primary.items()))
        finally:
            ctx.prec = saved

    def test_outcomes(self):
        rows = []
        s = SimpleNamespace(dir=10, basis_status="failed")
        self.assertFalse(_record(rows, s, {"err": "no optimum"}, "a", 1))
        self.assertTrue(_record(rows, s, {"cost": 1, "scale": 0, "converged": True}, "a", -1))
        self.assertTrue(_record(rows, s, {"cost": 0.5, "scale": 1, "converged": False}, "x", 1))
        _annotate(rows, [dict(k="x", sgn=1, t=0, status="budget")])
        self.assertEqual([r["verification"] for r in rows], ["lp_failed", "skipped", "budget"])
        self.assertEqual(rows[-1]["lp"], "cut_limit")
        self.assertTrue(rows[1]["zero_direction"])
        self.assertTrue(all(row["neutral"] == "failed" for row in rows))

    def test_receipt(self):
        with TemporaryDirectory() as tmp:
            file = Path(tmp) / "receipt.csv"
            with self.assertRaises(ReplayError):
                verify(RECORD, against=PLAN, expect_rounds=3, receipt=file)
            self.assertFalse(file.exists())
            rows = verify(RECORD, against=PLAN, expect_rounds=2, receipt=file)
            with file.open(newline="") as f:
                saved = list(csv.DictReader(f))
            self.assertEqual(len(saved), 3)
            for i in (1, 2):
                row = rows[i]
                self.assertEqual(row["input_sha256"], rows[i - 1]["state_digest"])
                self.assertEqual(
                    saved[i]["proved_sha256"], digest(read(RECORD / f"{i:02d}/proved.json"))
                )
                self.assertEqual(len(row["verifier_sha256"]), 64)
                self.assertEqual(row["bits"], 704)
