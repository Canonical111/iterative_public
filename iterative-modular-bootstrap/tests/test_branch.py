"""A signed moment is not an occupation number."""

import unittest

from iterative_modular_bootstrap.branch import cause
from iterative_modular_bootstrap.common import digest


class BranchGuard(unittest.TestCase):
    def setUp(self):
        self.s = {"known": [{"name": "vac"}, {"name": "a"}, {"name": "b"}]}
        self.moment = {
            "witness": {"kind": "moment", "sgn": 1, "key": [1, 2], "power": 1},
            "upper": "-1/4",
        }
        self.negative = {
            "witness": {"kind": "count", "key": [0, 1], "sgn": 1, "border": "1/2"},
            "upper": "-1/4",
        }

    def call(self, records):
        return cause(self.s, {"input": digest(self.s), "certs": list(records)})

    def test_wrong_round(self):
        other = self.s | dict(stage=3)
        with self.assertRaisesRegex(ValueError, "digest"):
            cause(other, {"input": digest(self.s), "certs": [self.negative]})
        with self.assertRaisesRegex(ValueError, "digest"):
            cause(self.s, [self.negative])

    def test_signed_first_moment_never_excludes(self):
        for records in [[self.moment], [self.negative, self.moment], [self.moment, self.negative]]:
            with self.assertRaisesRegex(ValueError, "Unsupported branch objective"):
                self.call(iter(records))

    def test_preflight_other_types(self):
        for kind in ("current", "delta", "both", "new", None):
            bad = {"witness": self.moment["witness"] | dict(kind=kind), "upper": "-1/2"}
            with self.assertRaises(ValueError):
                self.call([self.negative, bad])

    def test_actual_contradictions(self):
        self.assertIn("negative count", self.call([self.negative]))
        motions = [
            {"witness": {"kind": "move", "sgn": s, "key": [1]}, "upper": "-1/4"} for s in (1, -1)
        ]
        self.assertEqual(self.call(motions[:1]), "")
        self.assertEqual(self.call(motions), "disjoint a")
        count = lambda s, b, q: dict(
            witness=dict(kind="count", sgn=s, key=[0, 1], border=b), upper=q
        )
        self.assertIn("disjoint counts", self.call([count(1, "1", "1.7"), count(-1, "1", "-1.2")]))
        self.assertEqual(self.call([count(1, "0.9", "1.7"), count(-1, "1", "-1.2")]), "")
