"""Arithmetic regression tests. Run under an allocated CPU job."""

import json
import shutil
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from iterative_modular_bootstrap import ReplayError, run, verify
from iterative_modular_bootstrap.alternative import test as replay_one
from iterative_modular_bootstrap.api import _precision
from iterative_modular_bootstrap.common import digest, read, symmetry
from iterative_modular_bootstrap.moments import frame
from iterative_modular_bootstrap.proof import Proof
from iterative_modular_bootstrap.ranks import resolve
from iterative_modular_bootstrap.spec import initial, validate_plan
from iterative_modular_bootstrap.update import directed, update
from iterative_modular_bootstrap.witness import Contradiction

TESTS = Path(__file__).resolve().parent
EX = TESTS.parent / "examples"
REC = EX / "recorded"


def load_problem(name="t2"):
    return initial(read(EX / (name + ".json"))["problem"])


def counts(sign, border, upper, j=0, g=1):
    return dict(kind="count", sgn=sign, key=[j, g], border=border), upper


def dummy(state, kind, sign, key):
    use = [list(symmetry(state).labels) for _ in range(5)]
    n = len(symmetry(state).rows(3, 3, use))
    return dict(
        kind=kind, sgn=sign, key=key, orders=[3, 3], use=use, weights=[0] * n + [1], heat=[1]
    )


class BadRecords(TestCase):
    def change(self, fn, reason):
        with TemporaryDirectory() as t:
            root = Path(t) / "run"
            shutil.copytree(REC, root)
            p = root / "01/proved.json"
            batch = read(p)
            fn(batch["certs"][0])
            p.write_text(json.dumps(batch))
            with self.assertRaisesRegex(ReplayError, reason):
                verify(root)

    def test_exact_types(self):
        for change in [
            {"sgn": 1.0},
            {"sgn": True},
            {"key": [0.0, 1]},
            {"key": [0, True]},
            {"orders": [13, 9.0]},
            {"orders": [15, 9]},
            {"key": []},
            {"heat": []},
            {"weights": None},
        ]:
            with self.subTest(change=change):
                self.change(lambda item: item["witness"].update(change), "malformed")
        state = load_problem()
        item = read(REC / "01/proved.json")["certs"][0]
        w = item["witness"] | dict(sgn=1.0)
        with self.assertRaises(ValueError):
            Proof(state, w, 704)
        with self.assertRaises(ValueError):
            directed(w, item["upper"])
        for kind in ("move", "delta", "moment"):
            for value in (1.0, False):
                key = [1, 2] if kind == "moment" else [1]
                with self.assertRaises(ValueError):
                    update(state, [(dict(sgn=value, key=key, kind=kind), "0")])
        for power in (1.0, True, 3):
            with self.assertRaises(ValueError):
                update(state, [(dict(sgn=1, key=[1, 2], kind="moment", power=power), "0")])

    def test_continuum(self):
        # Positive tail, but a thermal weight of 0.001 cannot dominate
        # the unit step on the requested scalar-count interval.
        def weak(item):
            w = item["witness"]
            w["weights"] = [0] * len(w["weights"])
            w["weights"][-len(w["heat"])] = 0.001
            w["slopes"] = [0] * len(w["slopes"])

        self.change(weak, "Continuum positivity")

    def test_nonnegative_outside_prefix(self):
        # Move from the independent checker's negative-long-character control.
        # The thermal minorant below is > -1 throughout its prefix but < 0
        # immediately above 2.1 (and has a positive asymptotic tail).
        st = load_problem()
        move = dict(kind="move", key=[0], sgn=1, orders=[1, 1], heat=[1], weights=[1000, 0, 1])
        count = dict(
            kind="count",
            key=[0, 1],
            sgn=-1,
            orders=[1, 1],
            heat=[1, 2],
            border="2.1",
            weights=[0, 0, 1, -10],
        )
        from iterative_modular_bootstrap.common import floor, tag

        # On the unmodified problem the bad move also fails the earlier
        # spin-one current test. This synthetic floor removes just that
        # obstruction, while keeping the negative long character.
        no_short_one = dict(st, base={**st["base"], tag(1, 1): "1"})
        Proof(st, count, 704).segment(0, 1, floor(st, 0, 1), Q("2.1"), -1)
        for problem, w in [(no_short_one, move), (st, count)]:
            with self.subTest(kind=w["kind"]):
                with self.assertRaisesRegex(ValueError, "Continuum positivity"):
                    Proof(problem, w, 704).run()
                with self.assertRaisesRegex(ValueError, "Continuum positivity"):
                    replay_one((problem, dict(witness=w, upper="1e80"), 704))

    def test_thermal_tail(self):
        def missing(item):
            w = item["witness"]
            w["weights"][-len(w["heat"])] = 0

        self.change(missing, "positive slow thermal")

        def tiny(item):
            w = item["witness"]
            w["weights"][-len(w["heat"])] = "1e-3000"

        self.change(tiny, "failed tail")

    def test_border(self):
        self.change(lambda item: item["witness"].update(border="1"), "residual floor")
        self.change(
            lambda item: item["witness"].update(key=[1, 1], border="0.9877"), "possible current"
        )

    def test_current_and_short_character(self):
        state = load_problem("t45-pair")
        w = dummy(state, "current", -1, [2, 1])
        # A small thermal weight cannot bound a current count from above.
        w["weights"][-1] = 0.001
        replay_one((state, dict(witness=w, upper="1000"), 704))
        with self.assertRaisesRegex(ValueError, "Current positivity"):
            replay_one((state, dict(witness=w | {"sgn": 1}, upper="1000"), 704))
        fixed, _ = update(state, [(w, "-1.01"), (w | {"sgn": 1}, "2.51")])
        self.assertEqual(fixed["currents"][0]["n"], 2)
        with self.assertRaises(ValueError):
            Proof(fixed, w, 704)

    def test_recorded_line_witnesses(self):
        for label in ("paired_delta", "lines_count"):
            data = read(TESTS / "fixtures" / (label + ".json"))
            state = data.get("state", load_problem("t3-five-lines"))
            self.assertEqual(data["input"], digest(state))
            item = data["item"]
            replay_one((state, item, 832))
            if label == "paired_delta":
                item["witness"]["slopes"] = []
                with self.assertRaisesRegex(ValueError, "slopes"):
                    replay_one((state, item, 832))

    def test_high_spin_radius_and_precision(self):
        state = load_problem()
        state.promote(dict(j=31, g=1, name="high", n=1, lo="31.1", hi="31.2"))
        w = read(REC / "01/proved.json")["certs"][0]["witness"]
        proof = Proof(state, w, 704)
        self.assertGreaterEqual(proof.R, 31)
        proof.known()
        self.assertEqual(_precision(704, [dict(li=201, lr=73)]), 964)


class Updates(TestCase):
    def test_delta(self):
        st = initial(dict(c="1.2", dc=".001", centers=[".15"], dd=".05", cut=".2"))
        s, _ = update(st, [(dict(kind="delta", key=[1], sgn=sign), "1/2") for sign in (1, -1)])
        self.assertEqual(s["deltas"], [["1/8", "7/40"]])

    def test_counts(self):
        s = initial(dict(c="1.2", dc=".001", centers=[], cut=".2"))
        lower = counts(-1, "1", "-1.1")
        with self.assertRaisesRegex(Contradiction, "requires at least 2"):
            update(s, [lower, counts(1, "1", "1.5")])
        with self.assertRaisesRegex(Contradiction, "Negative residual"):
            update(s, [counts(1, "1", "-0.1")])
        r, _ = update(s, [lower, counts(1, ".9", "1.5")], False)
        self.assertEqual(len(r["known"]), 3)
        self.assertEqual(r["known"][2]["lo"], "9/10")
        self.assertEqual(r["known"][2]["hi"], "1")
        one = counts(-1, "6/5", "-.3", 1)
        self.assertEqual(len(update(s, [one], False)[0]["known"]), 1)
        t, _ = update(s, [one, counts(1, "1", "0.4", 1)], False)
        self.assertEqual([t["known"][1][k] for k in ["lo", "hi"]], ["1", "6/5"])

    def test_two_moments(self):
        st = initial(dict(c="1.2", dc=".001", centers=[], cut=".2"))
        s, _ = update(st, [counts(-1, "1", "-1.3")], False)
        m, r = frame(s, [1, 2])
        box = [
            (dict(kind="moment", key=[1, 2], power=p, sgn=sg), v)
            for p, sg, v in [(1, 1, "1/10"), (1, -1, "1/10"), (2, 1, "9/25"), (2, -1, "-1/4")]
        ]
        t, _ = update(s, box)
        a, b = t["known"][1:]
        # The directed square root can add one unit at its 45th place.
        self.assertTrue(0 <= m - 7 * r / 10 - Q(a["lo"]) <= r / 10**45)
        self.assertTrue(0 <= Q(b["hi"]) - (m + 7 * r / 10) <= r / 10**45)
        self.assertLess(Q(a["hi"]), Q(b["lo"]))

    def test_target_mapping(self):
        plan = read(EX / "t45-pair.json")
        s, opts = validate_plan(plan)
        targets = opts[-1]["targets"]
        with self.assertRaisesRegex(ValueError, "Missing target"):
            resolve(s, targets)
        for i, g in enumerate([3, 1, 3, -1, 3]):
            s.promote(dict(g=g, j=8, name=str(i), n=1))
        self.assertEqual(resolve(s, targets), [0, 1, 2, 21, 23, 25])
        plan["rounds"][0]["targets"] = [9999]
        with self.assertRaises(ValueError):
            validate_plan(plan)


class Prefix(TestCase):
    def test_continue(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp) / "interrupted"
            shutil.copytree(REC, root)
            (root / "final.json").unlink()
            (root / "02/new.json").unlink()
            with self.assertRaises(ReplayError):
                verify(root)
            checked = verify(root, against=EX / "t2.json", through=1, export=Path(tmp) / "tables")
            self.assertEqual(len(checked), 2)
            fresh = run(EX / "t2.json", Path(tmp) / "continued", through=2, from_run=root, after=1)
            self.assertEqual(fresh[1]["state_digest"], checked[1]["state_digest"])
            self.assertEqual(len(fresh), 3)
            data = read(root / "01/proved.json")
            data["input"] = "incorrect"
            (root / "01/proved.json").write_text(json.dumps(data))
            with self.assertRaisesRegex(ReplayError, "input digest"):
                run(EX / "t2.json", Path(tmp) / "bad", through=2, from_run=root, after=1)
            self.assertFalse((Path(tmp) / "bad").exists())

    def test_reject_false_claim(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp) / "fake"
            shutil.copytree(REC, root)
            (root / "final.json").unlink()
            (root / "contradiction.json").write_text('{"round":2}')
            with self.assertRaisesRegex(ReplayError, "not reproduced"):
                verify(root)

    def test_real_exclusion(self):
        from flint import ctx

        before = ctx.prec
        root = TESTS / "fixtures" / "empty-scalar"
        rows = verify(root, bits=832, expect_rounds=1)
        self.assertEqual(before, ctx.prec)
        self.assertEqual(rows[-1]["status"], "contradiction")
        self.assertIn("vac", rows[-1]["reason"])
        self.assertEqual(rows[-1]["c_max"], "")
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "changed"
            shutil.copytree(root, p)
            f = p / "contradiction.json"
            data = read(f)
            f.write_text(json.dumps(data | {"reason": "different conclusion"}))
            with self.assertRaisesRegex(ReplayError, "record changed"):
                verify(p)
