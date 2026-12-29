"""Proposal optimizations. Run on a CPU allocation with the rest of the suite."""

import gc
import math
import weakref
from fractions import Fraction as Q
from pathlib import Path
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import Mock, patch

import numpy as np

from iterative_modular_bootstrap import grow
from iterative_modular_bootstrap.common import read
from iterative_modular_bootstrap.design import Search
from iterative_modular_bootstrap.proof import Proof, a
from iterative_modular_bootstrap.simplex import SharedBasis, Warm, add_missing_bands
from iterative_modular_bootstrap.spec import validate_plan
from iterative_modular_bootstrap.thermal import Sweep, shift
from iterative_modular_bootstrap.update import update

EX = Path(__file__).resolve().parents[1] / "examples"
PLAN = read(EX / "t2.json")


class Repairs(TestCase):
    def setUp(self):
        self.st, configs = validate_plan(PLAN)
        self.cfg = configs[0]
        items = read(EX / "recorded/01/proved.json")["certs"]
        self.w = next(i["witness"] for i in items if i["witness"]["kind"] == "move")
        self.i = -len(self.w["heat"])

    def test_exact_addition(self):
        before = self.w["weights"].copy()
        moved = shift(self.w, Q(1, 10**45))
        self.assertEqual(self.w["weights"], before)
        self.assertEqual(Q(moved["weights"][self.i]) - Q(before[self.i]), Q(1, 10**45))
        with self.assertRaises(ValueError):
            shift(self.w, Q(-1))

    def test_thermal_response(self):
        # On short cells the different remainder bounds are negligible.
        # Check the full normalization, including the spin-one null.
        sweep = Sweep(self.st, self.w, bits=704)
        increment = Q(3, 7)
        shifted = Proof(self.st, shift(self.w, increment), 704)
        for short, spins in [(False, (0, 1, 2)), (True, (1, 2))]:
            for j in spins:
                u = Q(j) - Q(1, 80) if short else Q(j + 2)
                width = Q(1, 10**6)

                def local(p):
                    return p.local(
                        j,
                        1,
                        u,
                        width,
                        "short" if short else "long",
                        scale=not short,
                        order=23 if short else None,
                    )

                diff = local(shifted) - local(sweep.p)
                response = sweep.thermal(j, u, width, short)
                for t in (0, Q(1, 2), 1):
                    expected = a(increment) * response(a(t))
                    self.assertGreater(expected, 0)
                    self.assertLess(abs(diff(a(t)) - expected), abs(expected) * a(Q(1, 10**40)))

    def test_real_witness(self):
        # Force a tail failure on a recorded vector. Check the full repaired vector.
        bad = dict(self.w, weights=self.w["weights"].copy())
        bad["weights"][self.i] = -0.001
        with self.assertRaisesRegex(ValueError, "positive slow thermal"):
            Proof(self.st, bad, 448).run()
        fee = Sweep(self.st, bad, bits=448).propose()
        self.assertGreater(fee, Q(0.001))
        bound = Proof(self.st, shift(bad, fee), 448).run()
        self.assertIsInstance(bound, Q)
        with self.assertRaisesRegex(ArithmeticError, "cell budget"):
            Sweep(self.st, bad, cell_limit=1).propose()

    def test_policy(self):
        def first(st, w, cfg):
            return next(grow._repairs(st, w, 1.0, 1.0, cfg, 448))[1]

        self.assertEqual(first(self.st, self.w, self.cfg), 0)
        for kind in ("moment", "delta"):
            self.assertEqual(first(self.st, dict(self.w, kind=kind), self.cfg), 0)
        for family in ("z2", "zpair", "so37", "pf5"):
            self.assertGreater(first(dict(self.st, family=family), self.w, self.cfg), 0)
        self.assertGreater(first(self.st, dict(self.w, kind="count"), self.cfg), 0)
        self.assertGreater(first(self.st, self.w, dict(self.cfg, hybrid_repair=False)), 0)

    def test_inconclusive_sweep(self):
        def schedule(opts):
            return list(grow._repairs(self.st, self.w, 1.0, 1.0, opts, 448))

        with patch.object(Sweep, "propose", side_effect=ArithmeticError("bad response")):
            trials = schedule(self.cfg)
        self.assertEqual(trials[0], (self.w, 0.0))
        self.assertEqual(trials[1:], schedule(dict(self.cfg, hybrid_repair=False)))
        trace = {}
        with patch.object(Sweep, "propose", side_effect=AssertionError("bad cell")):
            self.assertEqual(
                list(grow._repairs(self.st, self.w, 1.0, 1.0, self.cfg, 448, trace)), trials
            )
        self.assertEqual(trace["repair_error"], "bad cell")
        self.assertEqual(trace["trials"], len(trials))
        self.assertTrue(trace["repair_route"].startswith("raw schedule"))

    def test_direct_is_never_evidence(self):
        # A successful estimate cannot certify a vector when the proof fails.
        fit = SimpleNamespace(mean=[1.0] * len(self.w["heat"]), L=13)
        with (
            patch.object(grow, "fit", fit, create=True),
            patch.object(Sweep, "propose", return_value=Q(1, 50)),
            patch.object(Proof, "run", side_effect=ValueError("bad sign")) as prove,
        ):
            trace = {}
            item, why = grow.certif(self.st, self.w, 0.0, 1.0, self.cfg, trace)
        self.assertTrue(trace["repair_route"].startswith("raw sweep schedule"))
        self.assertEqual(trace["trials"], prove.call_count)
        self.assertIsNone(item)
        self.assertEqual(why, "sign bad sign")
        self.assertGreaterEqual(prove.call_count, 3)


class Reuse(TestCase):
    def test_objective_releases_model(self):
        enabled = gc.isenabled()
        gc.disable()
        try:
            model = Warm(np.ones(1), 1, 2, np.ones((1, 1)), np.zeros(1), {})
            reference = weakref.ref(model.h)
            del model
            self.assertIsNone(reference(), "HiGHS retained the model until cycle collection")
        finally:
            if enabled:
                gc.enable()

    def test_import_status(self):
        # A solver that completes a singular start can return kOk and
        # different statuses. Compare the import before any iteration.
        from highspy import HighsBasis, HighsStatus
        from highspy import HighsBasisStatus as Slot

        b = HighsBasis()
        b.valid = True
        b.col_status = [Slot.kBasic]
        b.row_status = [Slot.kLower]
        labels = [("band", 0)]
        start = SharedBasis(b, labels)
        solver = Mock(n=1)
        solver.h.setBasis.return_value = HighsStatus.kOk
        solver.h.getBasis.return_value = SimpleNamespace(
            valid=True, col_status=[Slot.kLower], row_status=[Slot.kBasic]
        )
        start.restore(solver, labels)
        self.assertEqual(solver.basis_changes, 2)

    def test_options(self):
        for key in ("hybrid_repair", "reuse_basis"):
            with self.assertRaises(ValueError):
                validate_plan(dict(PLAN, rounds=[{key: 1}]))
            _, cfg = validate_plan(dict(PLAN, rounds=[{key: False}]))
            self.assertFalse(cfg[0][key])

    def test_full_grid_separation(self):
        # The endpoints are feasible. An unsampled interior node is violated.
        model = Mock(D=1)
        model.h.getSolution.return_value = SimpleNamespace(col_value=[1.0, 0.25])
        a = np.array([[[1.0], [-1.0], [1.0]]])
        b = np.array([[0.0, 0.5, 0.0]])
        keep = np.array([[True, False, True]])
        matrix = np.column_stack((a.ravel(), np.ones(3)))
        labels = []

        def separate():
            return add_missing_bands(model, a, np.ones(1), matrix, b, keep, labels)

        self.assertTrue(separate())
        self.assertEqual(labels, [("band", 1)])
        self.assertTrue(keep.all())
        np.testing.assert_equal(model.rows.call_args.args[0], matrix[[1]])
        np.testing.assert_equal(model.rows.call_args.args[1], np.array([0.5]))
        self.assertFalse(separate())

    def test_scope_and_retry(self):
        for keys in ({"full": False}, {"warm": False}, {"reuse_basis": False}):
            st, opts = validate_plan(dict(PLAN, rounds=[keys]))
            search = Search(st, opts[0])
            search.prepare_basis()
            self.assertIsNone(search.basis)
        st, opts = validate_plan(PLAN)
        search = Search(st, opts[0])
        search.prepare_basis()
        self.assertIsNotNone(search.basis)
        search.focus((0, 1))
        cold = {"cost": 2.0, "converged": True}
        with patch.object(search, "_solve", side_effect=[{"err": "failed"}, cold]) as solve:
            self.assertIs(search.run(0.1, 1), cold)
            self.assertIsNotNone(solve.call_args_list[0].args[-1])
            self.assertIsNone(solve.call_args_list[1].args[-1])

    def test_rejected_seed(self):
        st, opts = validate_plan(PLAN)
        search = Search(st, opts[0])
        with patch("iterative_modular_bootstrap.simplex.seed_grid", side_effect=ArithmeticError):
            search.prepare_basis()
        self.assertIsNone(search.basis)
        search.prepare_basis()
        search.focus((0, 1))
        self.assertIsNotNone(search.basis)
        original = search.run(0.1, 1)
        self.assertTrue(original["converged"])
        # Lose a previously nonbasic row. A cold retry must clear the unusable seed.
        search.count_basis[1].rows[("local", -1.0)] = object()
        fallback = search.run(0.12, 1)
        self.assertTrue(fallback["converged"])
        self.assertNotIn(1, search.count_basis)
        cold = search._solve(0.12, 1, None, None, False, False, None)
        self.assertEqual(fallback["start"], "count")
        self.assertIn("Incompatible seed", fallback["retry_reason"])
        self.assertEqual(fallback["retry_pivots"], cold["first_pivots"])
        for key in ("cost", "weights", "converged", "nit"):
            self.assertEqual(fallback[key], cold[key])

    def test_skips_line_seed(self):
        for name in ("t3-lines", "t45-pair"):
            plan = read(EX / f"{name}.json")
            st, opts = validate_plan(plan)
            cfg = dict(opts[0], full=True, warm=True, reuse_basis=True)
            search = Search(st, cfg)
            with patch("iterative_modular_bootstrap.simplex.seed_grid") as neutral:
                search.prepare_basis()
            neutral.assert_not_called()
            self.assertIsNone(search.basis)

    def test_count_scan(self):
        st, opts = validate_plan(PLAN)
        search = Search(st, opts[0])
        search.prepare_basis()
        search.focus((0, 1))
        lower_success = False
        for sign, tau in (
            (-1, 1.02),
            (-1, 1.5),
            (-1, 0.84),
            (1, 0.1),
            (1, 0.21),
            (-1, 0.32),
            (-1, 0.04),
            (1, 0.07),
            (-1, 0.21),
        ):
            a = search.run(tau, sign)
            self.assertTrue(a.get("converged"))
            self.assertIn(sign, search.count_basis)
            b = search._solve(tau, sign, None, None, False, False, None)
            self.assertTrue(b.get("converged"))
            self.assertAlmostEqual(a["cost"], b["cost"], delta=2e-5)
            self.assertEqual(math.floor(a["cost"] + 0.003), math.floor(b["cost"] + 0.003))
            lower_success |= sign < 0 and a["cost"] < -0.003
        self.assertTrue(lower_success)
        search.focus((1, 1))
        self.assertFalse(search.count_basis)

    def test_carried_basis(self):
        st, opts = validate_plan(PLAN)
        search = Search(st, opts[0] | dict(known_polish=0, polish=0, margin=0))
        search.prepare_basis()
        search.focus((0, 1))
        first = search.run(0.21, 1)
        self.assertEqual(first["start"], "neutral")
        repeat = search.run(0.21, 1)
        self.assertEqual(repeat["start"], "count")
        self.assertFalse(repeat.get("retry_reason"))
        self.assertLessEqual(repeat["first_pivots"], 3)
        self.assertAlmostEqual(first["cost"], repeat["cost"], delta=2e-5)
        search.cfg["maxiter"] = 1
        bad = search.run(1.23, -1)
        self.assertIn("IterationLimit", bad["retry_reason"])
        self.assertIn("IterationLimit", bad["err"])

    def test_movements_and_moments(self):
        st, opts = validate_plan(PLAN)
        data = read(EX / "recorded/01/proved.json")["certs"]
        st, _ = update(st, [(x["witness"], x["upper"]) for x in data], opts[0]["exact"])
        self.assertEqual(st, read(EX / "recorded/01/new.json"))
        search = Search(st, opts[1] | dict(known_polish=0, polish=0))
        search.prepare_basis()
        frozen = {k: getattr(search, k).copy() for k in ("c", "D", "F", "tr")}
        # Vacuum, first promoted scalar, first promoted spin-1 and a true
        # scalar pair including overlap. All have nonzero band right sides.
        for slot, power in [(0, 0), (14, 0), (18, 0), (14, 1), (14, 2)]:
            level = st["known"][slot]
            search.focus((level["j"], level["g"]), move=slot)
            for k, earlier in frozen.items():
                np.testing.assert_array_equal(earlier, getattr(search, k))
            objective = ((14, 15), power) if power else None
            for sign in (1, -1):
                with self.subTest(slot=slot, power=power, sign=sign):
                    warm = search.run(0.02, sign, move=slot, moment=objective)
                    cold = search._solve(0.02, sign, slot, objective, False, False, None)
                    self.assertTrue(warm.get("converged") and cold.get("converged"))
                    self.assertEqual(warm["start"], "neutral")
                    self.assertFalse(warm.get("retry_reason"))
                    self.assertAlmostEqual(warm["cost"], cold["cost"], delta=2e-5)
