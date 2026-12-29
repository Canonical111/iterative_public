"""Black-box worker tests and adversarial state transitions. Run on a compute node."""

import copy
import json
import shutil
import sys
import tempfile
import unittest
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import logic
from records import Unverified, decode, fingerprint, read
from snapshot import check_side, printed, table
from verify import Source, audit, controls, prove, resolve

ROOT = HERE.parent
DEMO = ROOT / "examples" / "recorded"


def load(name):
    return read(DEMO / name)


def bound(w, cap="1000000000000"):
    return {"upper": cap, "witness": w}


def thermal(j, g, scale=10, kind="count", edge="21/10"):
    w = {
        "kind": kind,
        "key": [j, g],
        "sgn": 1,
        "orders": [1, 1],
        "heat": [1],
        "weights": [0, 0, scale],
    }
    if kind == "count":
        w["border"] = edge
    return bound(w)


def check(first, item):
    w = item["witness"]
    batch = {"input": fingerprint(first), "certs": [item]}
    return prove(first, batch, tuple(w["orders"]), 1, 384)


class Records(unittest.TestCase):
    def test_reject_json(self):
        for s in ('{"key":2,"key":3}', "[NaN]", "[1e999]", "[-Infinity]"):
            with self.assertRaises(Unverified):
                decode(s)

    def test_initial_charge(self):
        plan = load("plan.json")["problem"]
        s = load("start.json")
        logic.initial(s, plan)
        for edited in [
            plan | {"dc": "0.0009"},
            plan | {"cut": "2.1"},
            plan | {"c": 1.148},
        ]:
            with self.assertRaises(Unverified):
                logic.initial(s, edited)

    def test_scalar_cut_is_not_spin_one(self):
        s = load("start.json")
        low = logic.band(s["known"][0])[0]
        self.assertEqual(logic.floor_at(s, (0, 1), {}), low + 2)
        self.assertEqual(logic.floor_at(s, (1, 1), {}), low + 1)
        with self.assertRaises(Unverified):
            logic.frame(s | {"scalar_cut": False})

    def test_reject_sign_and_key(self):
        first = load("start.json")
        item = load("01/proved.json")["certs"][0]
        for edits in (
            {"sgn": 1.0},
            {"sgn": True},
            {"key": [False, 1]},
            {"key": [0, 1.0]},
            {"orders": [13, 9.0]},
            {"kind": "other"},
            {"border": 0.5},
            {"key": [0, 0]},
            {"power": 1},
        ):
            with self.assertRaises(Unverified):
                check(first, item | {"witness": item["witness"] | edits})

    def test_power_and_rank(self):
        s = load("01/new.json")
        item = next(
            x
            for x in load("02/proved.json")["certs"]
            if x["witness"]["kind"] == "moment"
        )
        row = item["witness"]
        for edits in [
            {"power": True},
            {"power": 2.0},
            {"key": row["key"][::-1]},
            {"key": [1, 14]},
        ]:
            with self.assertRaises(Unverified):
                check(s, item | {"witness": row | edits})

    def test_foreign_batch(self):
        with self.assertRaisesRegex(Unverified, "this input"):
            logic.proof_batch(load("start.json"), load("02/proved.json"), (17, 13))

    def test_tamper_floor_and_slot(self):
        old = load("start.json")
        batch = load("01/proved.json")["certs"]
        good = load("01/new.json")
        logic.transition(old, good, batch, False)
        for key in (
            "base",
            "vacuum",
            "slot",
            "multiplicity",
            "order",
            "delta",
            "extra",
        ):
            bad = copy.deepcopy(good)
            if key == "base":
                bad["base"]["1p"] = "9"
            if key == "vacuum":
                bad["known"][0]["lo"] = bad["known"][0]["hi"]
            if key == "slot":
                bad["known"][-1]["hi"] = bad["known"][-1]["lo"]
            if key == "multiplicity":
                bad["known"][-1]["n"] = True
            if key == "order":
                bad["known"][-2:] = bad["known"][-2:][::-1]
            if key == "delta":
                bad["deltas"][0][0] = bad["deltas"][0][1]
            if key == "extra":
                bad["base"]["4p"] = "7"
            with self.subTest(key=key), self.assertRaises(Unverified):
                logic.transition(old, bad, batch, False)

    def test_rank_name(self):
        s = load("01/new.json")
        self.assertEqual(
            resolve(s, [0, {"spin": "0", "rank": 14, "sector": 1}]), [0, 14]
        )
        with self.assertRaises(Unverified):
            resolve(s, [{"spin": "1", "rank": 80, "sector": 1}])

    def test_prefix_is_a_group(self):
        s = load("start.json")
        a, b = thermal(1, 1, edge="3"), thermal(1, 1, edge="3")
        b["witness"]["sgn"] = -1
        # Exactly three through the shared border, but no bound between ranks 1 and 2.
        c = logic.Counts(
            s, {}, (1, 1), [(a["witness"], Q(37, 10)), (b["witness"], Q(-23, 10))]
        )
        self.assertGreater(c.top(1), c.bottom(2))
        self.assertEqual(c.top(3), c.bottom(4))

    def test_current_resolution(self):
        s = load("start.json")
        a = thermal(1, 1, kind="current")["witness"]
        b = a | {"sgn": -1}
        c = logic.Counts(s, {}, (1, 1), [(a, Q(3, 2)), (b, Q(-1, 3))])
        with self.assertRaises(Unverified):
            c.remove_short(0)
        c.remove_short(1)

    def test_negative_moment_is_not_an_exclusion(self):
        s = load("01/new.json")
        w = {"kind": "moment", "sgn": 1, "power": 1, "key": [14, 15]}
        with self.assertRaisesRegex(ValueError, "No contradiction"):
            logic.exclusion(s, [bound(w, "-1/4")])

    def test_exact_roots(self):
        for x in (Q(0), Q(1, 9), Q(1, 7), Q(2, 3), Q(1, 10**300)):
            a, b = logic.directed_root(x)
            self.assertTrue(a * a <= x <= b * b)
            self.assertEqual(a == b, x in (Q(0), Q(1, 9), Q(1, 10**300)))


class Arithmetic(unittest.TestCase):
    def test_tighter_same_integer(self):
        s = load("start.json")
        item = load("01/proved.json")["certs"][0]
        self.assertEqual(int(Q(item["upper"])), 4)
        check(s, item)
        with self.assertRaisesRegex(Unverified, "upper bound not justified"):
            check(s, item | {"upper": "4.5"})

    def test_short_only(self):
        # Long characters satisfy the zero bound in both cases. The smaller
        # coefficient cannot majorize the short pair by one.
        check(load("start.json"), thermal(1, 1, 3, "current"))
        with self.assertRaisesRegex(Unverified, "current spin=1"):
            check(load("start.json"), thermal(1, 1, 1, "current"))

    def test_prefix_extends_past_majorant(self):
        s = load("start.json")
        check(s, thermal(0, 1))
        with self.assertRaisesRegex(Unverified, "long spin=0"):
            check(s, thermal(0, 1, edge="3"))

    def test_wrong_tail(self):
        with self.assertRaisesRegex(Unverified, "thermal"):
            check(load("start.json"), thermal(0, 1, -1))

    def test_bad_long_character(self):
        bad = thermal(0, 1, kind="move")
        bad["witness"].update(key=[0], weights=[1000, 0, 1])
        with self.assertRaisesRegex(Unverified, "long spin"):
            check(load("start.json"), bad)

    def test_arithmetic_records(self):
        line = read(ROOT / "tests/fixtures/lines_count.json")
        # Standalone state controls test only the specified inequality.
        base = read(ROOT / "tests/fixtures/paired_delta.json")
        self.assertEqual(fingerprint(base["state"]), base["input"])
        check(base["state"], base["item"])
        prior = read(ROOT / "examples/t3-five-lines.json")["problem"]
        a, radius = Q(prior["c"]), Q(prior["dc"])
        v0, v1 = (1 - a - radius) / 12, (1 - a + radius) / 12
        known = [{"j": 0, "g": 1, "name": "vac", "n": 1, "lo": str(v0), "hi": str(v1)}]
        delta = []
        for i, (d, g) in enumerate(
            zip(prior["centers"], prior["charges"], strict=True), 1
        ):
            l, h = Q(d) - Q(prior["dd"]), Q(d) + Q(prior["dd"])
            delta.append([str(l), str(h)])
            known.append(
                {
                    "j": 0,
                    "g": g,
                    "n": 1,
                    "name": f"s{i}",
                    "lo": str(v0 + l),
                    "hi": str(v1 + h),
                }
            )
        state = {
            "version": 1,
            "base": {},
            "gauge": False,
            "family": "so37",
            "mode": "3",
            "cut": prior["cut"],
            "known": known,
            "deltas": delta,
            "stage": 0,
        }
        self.assertEqual(fingerprint(state), line["input"])
        logic.initial(state, prior)
        check(state, line["item"])

    def test_two_rounds(self):
        rows, evidence = audit(
            Source(DEMO),
            load("plan.json"),
            workers=1,
            bits=384,
            progress=lambda *args, **kwargs: None,
        )
        self.assertEqual(len(evidence), 82)
        self.assertEqual(rows[-1]["output_sha256"], fingerprint(load("final.json")))

    def test_exclusion(self):
        d = ROOT / "tests/fixtures/empty-scalar"
        rows, detail = audit(
            Source(d),
            read(d / "plan.json"),
            workers=1,
            bits=384,
            progress=lambda *args, **kwargs: None,
        )
        self.assertEqual(len(detail), 5)
        self.assertEqual(rows[-1]["status"], "contradiction")


class EndToEnd(unittest.TestCase):
    def audit_fixture(self, folder, plan=None, **kwargs):
        return audit(
            Source(folder),
            plan or read(folder / "plan.json"),
            workers=1,
            bits=384,
            progress=lambda *args, **kw: None,
            **kwargs,
        )

    def test_legacy_options(self):
        plan = load("plan.json")
        plan["common"].update(hybrid_repair=False, reuse_basis=False)
        source = Source(DEMO)
        st = load("start.json")
        controls(plan, None, source, 1, st)
        for key in ("hybrid_repair", "reuse_basis"):
            with self.subTest(key=key), self.assertRaisesRegex(Unverified, key):
                controls(dict(plan, common=plan["common"]|{key:True}), None, source, 1, st)

    def test_external_plan_changes(self):
        for change in ({"cut": "2.001"}, {"dc": "0.00001"}, {"coupled": False}):
            p = load("plan.json")
            p["problem"].update(change)
            with self.assertRaises(Unverified):
                self.audit_fixture(DEMO, p)

    def test_prefix_and_broken_end(self):
        p = read(ROOT / "examples/t2.json")
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work) / "case"
            shutil.copytree(DEMO, folder)
            shutil.rmtree(folder / "02")
            with self.assertRaisesRegex(Unverified, "unexpected rounds"):
                self.audit_fixture(folder, p)
            rows, _ = self.audit_fixture(folder, p, prefix=1)
            self.assertEqual(rows[0]["output_sha256"], fingerprint(load("01/new.json")))

    def test_forged_exclusion(self):
        # Everything hashes consistently, but a zero-length list of
        # inequalities cannot contradict the input. Ignore the prose.
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work) / "case"
            shutil.copytree(ROOT / "tests/fixtures/empty-scalar", folder)
            stored = folder / "01/proved.json"
            a = read(stored)
            a["certs"] = []
            stored.write_text(json.dumps(a))
            terminal = folder / "contradiction.json"
            terminal.write_text(json.dumps(read(terminal) | {"proved": fingerprint(a)}))
            with self.assertRaisesRegex(ValueError, "No contradiction"):
                self.audit_fixture(folder)

    def test_table_rounding(self):
        printed(Q(1, 3), "0." + "3" * 28, False, "left")
        printed(Q(1, 3), "0." + "3" * 27 + "4", True, "right")
        with self.assertRaises(Unverified):
            printed(Q(1, 3), "0." + "3" * 28, True, "inward")
        with self.assertRaises(Unverified):
            printed(Q(1, 3), "0." + "3" * 27 + "5", True, "too loose")

    def test_altered_rank_table(self):
        rows = [r for r in table(ROOT, "levels") if r["run"] == "T2derive"]
        summary = next(r for r in table(ROOT, "summary") if r["run"] == "T2derive")
        inputs = [r for r in rows if r["added"] == "0"]
        inputs[0]["rank"] = "7"
        with self.assertRaisesRegex(Unverified, "Incorrect label or rank"):
            check_side(
                load("start.json"), summary | {"count": str(len(inputs))}, inputs
            )


if __name__ == "__main__":
    unittest.main()
