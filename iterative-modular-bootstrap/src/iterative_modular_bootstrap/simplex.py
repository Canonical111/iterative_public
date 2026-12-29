"""Optional LP acceleration. Keep the basis as new violating rows enter.
Nothing returned here is used in a bound until the Arb tests pass.
"""

import numpy as np
from highspy import Highs as _Highs
from highspy import HighsModelStatus, HighsStatus
from scipy.sparse import csr_matrix


class Warm:
    def __init__(self, c, D, scale, low, lb, options):
        h = self.h = _Highs()
        self.n = len(c)
        self.D = D
        self.status = ""
        self.start_pivots = None
        self.basis_changes = 0
        for k, v in dict(
            output_flag=False,
            threads=1,
            parallel="off",
            solver="simplex",
            primal_feasibility_tolerance=1.0e-8,
            dual_feasibility_tolerance=1.0e-8,
            simplex_iteration_limit=int(options.get("maxiter", 9000)),
        ).items():
            if h.setOptionValue(k, v) != HighsStatus.kOk:
                raise ArithmeticError(f"HiGHS rejected option {k}")
        lo = np.zeros(len(c))
        lo[:D] = -scale
        hi = np.full(len(c), np.inf)
        hi[:D] = scale
        if (
            h.addCols(
                len(c),
                c,
                lo,
                hi,
                0,
                np.zeros(len(c) + 1, np.int32),
                np.empty(0, np.int32),
                np.empty(0),
            )
            != HighsStatus.kOk
        ):
            raise ArithmeticError("Invalid LP columns")
        self.rows(low, lb)

    def rows(self, L, b):
        if not len(L):
            return
        M = csr_matrix(L)
        r = self.h.addRows(len(L), b, np.full(len(L), np.inf), M.nnz, M.indptr, M.indices, M.data)
        if r == HighsStatus.kError:
            raise ArithmeticError("invalid LP rows")

    def solve(self, F, rhs):
        h = self.h
        self.rows(F, rhs)
        rc = h.run()
        status = h.getModelStatus()
        if rc == HighsStatus.kError or status != HighsModelStatus.kOptimal:
            self.status = f"{rc} / {status}"
            return None
        if self.start_pivots is None:
            self.start_pivots = h.getInfo().simplex_iteration_count
        return np.array(h.getSolution().col_value[: self.D]), h.getObjectiveValue()


class SharedBasis:
    """One neutral solve per full-space round. Keep only row identities and statuses.

    For a fixed full projection every objective has the same variables, costs,
    column bounds and epigraph matrix. The right sides and local cuts change.
    A basic row slack can be dropped from the basis with its defining row.
    Reinsert that row later with a basic slack if the new solution violates it.
    Never transfer floating point values or certificates between objectives.
    """

    def __init__(self, basis, labels):
        self.basis_type = type(basis)
        self.columns = basis.col_status
        status = basis.row_status
        if not basis.valid or not status or len(status) != len(labels):
            raise ArithmeticError("No reusable simplex basis")
        self.basic = type(status[0]).kBasic
        self.rows = {label: s for label, s in zip(labels, status, strict=True) if s != self.basic}
        self.known = [i for tag, i in self.rows if tag == "band"]
        self.grid = [i for tag, i in self.rows if tag == "grid"]
        self.local = [u for tag, u in self.rows if tag == "local"]

    def restore(self, warm, labels):
        # Rebuild in the exact insertion order of the fresh model.
        if len(self.columns) != warm.n or not self.rows.keys() <= set(labels):
            raise ArithmeticError("Incompatible seed rows or columns")
        b = self.basis_type()
        b.col_status = self.columns
        b.row_status = [self.rows.get(label, self.basic) for label in labels]
        if warm.h.setBasis(b) != HighsStatus.kOk:
            raise ArithmeticError("HiGHS rejected the proposed basis")
        # HiGHS can complete a singular basis even with kOk. Report changes
        # at import, before any pivots. An optimal fresh solve is still required.
        actual = warm.h.getBasis()
        if not actual.valid:
            raise ArithmeticError("HiGHS has no valid basis after import")
        warm.basis_changes = sum(
            received != expected
            for received, expected in zip(
                actual.col_status + actual.row_status, b.col_status + b.row_status, strict=True
            )
        )


def seed_grid(fit):
    """Discover the constraining rows without any count or displacement RHS."""
    n, m, d = fit.D.shape
    cfg = fit.cfg
    low = np.column_stack((fit.D.reshape(-1, d), np.eye(n).repeat(m, axis=0)))
    model = Warm(np.r_[fit.c, np.ones(n)], d, cfg.get("box", 150.0), low, np.zeros(n * m), cfg)
    rhs = np.full(len(fit.F), cfg.get("margin", 0.00002), dtype=float)
    used = np.zeros(len(rhs), bool)
    labels = [("band", i) for i in range(n * m)]
    rows = fit.initial
    for _ in range(cfg.get("steps", 35)):
        used[rows] = True
        labels.extend(("grid", i) for i in rows)
        result = model.solve(fit.F[rows], rhs[rows])
        if result is None:
            raise ArithmeticError(f"Neutral grid solve failed {model.status}")
        x, _ = result
        hit = fit.grid_minima(fit.F @ x - rhs, used)
        if not len(hit):
            return SharedBasis(model.h.getBasis(), labels)
        rows = np.sort(hit)
    raise ArithmeticError("Neutral grid did not converge")


def add_missing_bands(model, D, x, low, lb, included, labels):
    """Price every omitted epigraph row on the original known-band mesh."""
    slack = np.asarray(model.h.getSolution().col_value[model.D :])
    violated = (D @ x + slack[:, None] - lb < -1.0e-7) & ~included
    if not np.any(violated):
        return False
    ids = np.flatnonzero(violated)
    model.rows(low[ids], lb.ravel()[ids])
    labels.extend(("band", i) for i in ids)
    included |= violated
    return True
