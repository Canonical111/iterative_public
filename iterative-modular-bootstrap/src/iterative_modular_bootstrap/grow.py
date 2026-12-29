"""Cut the unknown spectrum into prefixes of provable occupation. Feed them back."""

import math
import os
import time
from fractions import Fraction as Q

from .common import (
    digest,
    echo,
    floor,
    has_cur,
    par,
    read,
    save,
    sectors,
    table,
    tag,
    workers,
)
from .design import Search
from .proof import LooseEstimate, Proof
from .ranks import resolve
from .update import summary, update


def candidate(f, r, key, sgn, border=None):
    c = dict(
        kind="count" if border is not None else "move",
        key=list(key),
        sgn=sgn,
        border=str(border) if border is not None else "",
        orders=[f.li, f.lr],
        heat=f.heat,
        weights=r["weights"].copy(),
    )
    if "slopes" in r:
        c["slopes"] = r["slopes"]
    if f.pf:
        c["use"] = f.kernel.use
    return c


def _repairs(state, cand, budget, price, cfg, bits, trace=None):
    """Yield trial vectors lazily. Only an Arb result can certify a proposal."""

    def trial(route, vector, fee):
        if trace is not None:
            trace["trials"] = trace.get("trials", 0) + 1
            trace["repair_route"] = (trace.get("repair_route", "") + " " + route).strip()
        return vector, fee

    i = -len(cand["heat"])
    init = cand["weights"][i]
    if not math.isfinite(float(init)):
        if trace is not None:
            trace["repair_error"] = "nonfinite thermal weight"
        return
    if (
        cfg.get("hybrid_repair", True)
        and not state["gauge"]
        and state.get("family", "ordinary") == "ordinary"
        and cand["kind"] in ("move", "delta", "moment")
    ):
        from .thermal import Sweep, shift

        if Q(init) > 0:
            yield trial("raw", cand, 0.0)
        try:
            correction = Sweep(
                state, cand, bits=bits, cell_limit=cfg.get("max_cells", 40000)
            ).propose()
        except (ValueError, ArithmeticError, AssertionError, RuntimeError) as exc:
            if trace is not None:
                trace["repair_error"] = str(exc) or type(exc).__name__
            # An inconclusive estimate only changes how we choose the next trial.
            if cfg.get("explain"):
                echo("thermal proposal failed", str(exc))
        else:
            if correction:
                yield trial("sweep", shift(cand, correction), float(correction))

    # Counts only use the integer part of the bound. They and line systems
    # keep the fast schedule, also used if the direct proposal failed.
    fee = cfg.get("feescale", 1.0)
    fees = [
        min(0.00012 * fee, budget * 0.16 / price),
        min(0.001 * fee, budget * 0.56 / price),
        0.91 * budget / price,
    ]
    if cfg.get("adaptive_repair") and budget > 0.01:
        # When objectives are very negative, a jump from a fixed 0.001
        # all the way to 91% of the nominal LP budget can skip a working
        # correction. The evaluator always prices the modified vector.
        fractions = [0.0003, 0.003, 0.022, 0.10, 0.30, 0.59, 0.82]
        if budget > 10:
            fractions = [0.007, 0.05, 0.21, 0.55, 0.82]
        fees = [x * budget / price for x in fractions] + ([fees[0]] if budget <= 10 else [])
    for z in sorted(set(fees)):
        if init + z > 0:
            weights = cand["weights"].copy()
            weights[i] = init + z
            yield trial("schedule", dict(cand, weights=weights), z)


def certif(state, cand, cost, goal, cfg, trace=None):
    if trace is not None:
        trace.update(repair_route="", repair_error="", trials=0)
    budget = goal - cost
    if budget <= 0:
        return None, "LP"
    if cfg.get("refine"):
        cand = dict(cand, refine=True)
    price = abs(float(fit.mean[-len(cand["heat"])]))
    bits = cfg.get("bits", max(320, 4 * fit.L + 160))
    msg = ""
    for trial, z in _repairs(state, cand, budget, price, cfg, bits, trace=trace):
        p = None
        try:
            p = Proof(state, trial, bits)
            p.proposal_cells = cfg.get("max_cells")
            if cfg.get("early"):
                p.discard_at = goal
            hi = p.run()
        except LooseEstimate:
            return None, "budget"
        except (ValueError, ArithmeticError) as e:
            if cfg.get("explain"):
                echo(
                    "reject",
                    cand["key"],
                    cand.get("power"),
                    cand["sgn"],
                    cand["border"],
                    cost,
                    z,
                    price,
                    str(e),
                    float(p.mass) if hasattr(p, "mass") else None,
                )
            msg = str(e)
            continue
        if cfg.get("explain"):
            echo(
                "probe",
                cand["key"],
                cand.get("power"),
                cand["sgn"],
                cand["border"],
                cost,
                z,
                price,
                float(hi),
            )
        if hi >= goal:
            return None, "budget"
        return dict(witness=trial, upper=str(hi), fee=z, cost=cost, tail=p.R, nt=p.nt), "ok"
    return None, "sign " + msg


def _record(proposals, search, sol, name, sign, offset=0):
    """Keep failed solves and cutoff skips visible alongside successful proposals."""
    ok = "cost" in sol
    proposals.append(
        dict(
            k=name,
            sgn=sign,
            t=offset,
            cost=sol.get("cost", ""),
            steps=sol.get("nit", ""),
            scale=sol.get("scale", ""),
            dim=search.dir,
            lp=("ok" if sol.get("converged") else "cut_limit") if ok else "failed",
            detail=sol.get("err", ""),
            neutral=search.basis_status,
            start=sol.get("start", ""),
            first_pivots=sol.get("first_pivots", ""),
            basis_changes=sol.get("basis_changes", ""),
            retry_reason=sol.get("retry_reason", ""),
            retry_pivots=sol.get("retry_pivots", ""),
            cache_error=sol.get("cache_error", ""),
            basis_scale=sol.get("basis_scale", ""),
            link_scale=sol.get("link_scale", ""),
            zero_direction=sol["scale"] == 0 if ok else "",
            verification="skipped" if ok else "lp_failed",
        )
    )
    return ok


def _annotate(proposals, attempts):
    tested = {(r["k"], r["sgn"], r["t"]): r["status"] for r in attempts}
    for r in proposals:
        r["verification"] = tested.get((r["k"], r["sgn"], r["t"]), r["verification"])


def records(key):
    f = fit
    st = f.st
    j, g = key
    t0 = time.perf_counter()
    cfg = f.cfg | f.cfg.get("scan_options", {}).get(tag(j, g), {})
    both = g == 0
    if both:
        assert f.charged and cfg.get("dense_pair")
    f.focus((j, 1) if both else key)
    grid = cfg.get(
        "grid",
        [
            0.008,
            0.023,
            0.042,
            0.065,
            0.09,
            0.12,
            0.16,
            0.21,
            0.27,
            0.34,
            0.43,
            0.53,
            0.65,
            0.8,
            1.0,
            1.25,
            1.55,
        ],
    )
    goal = cfg.get("limit", 4)
    lo = floor(st, j, 1 if both else g)
    if both:
        assert lo == floor(st, j, -1) and not any(r["j"] == j for r in st["known"])
    lp = []
    jobs = {1: [], -1: []}
    for sgn in [1, -1]:
        trial = cfg.get("grid_upper" if sgn == 1 else "grid_lower", grid)
        for tau in trial if sgn == 1 else trial[::-1]:
            if (
                sgn == 1
                and cfg.get("truncate")
                and len(jobs[sgn]) > 0
                and jobs[sgn][-1][1] > goal + int(cfg.get("probe_all", False))
            ):
                break
            if sgn == -1 and cfg.get("truncate") and len(jobs[sgn]) > 0 and jobs[sgn][-1][1] >= 0:
                break
            r = f.run(tau, sgn, both=both)
            if not _record(lp, f, r, tag(j, g), sgn, tau):
                continue
            obj = r["cost"]
            w = candidate(f, r, key, sgn, lo + Q(str(tau)))
            if both:
                w["kind"] = "both"
            jobs[sgn].append((tau, obj, w))
    approved = []
    attempts = []
    val = {}

    # For the fast search there is no need to certify a count pair that
    # cannot close a prefix. Keep only the gap if none can close.
    def optimistic(obj):
        return math.floor(obj + cfg.get("buffer", 0.003))

    def possible(ceilings):
        return max(
            [0]
            + [
                n
                for n in range(1, goal + 1)
                if any(
                    m <= n and any(v <= t and optimistic(obj) <= -n for v, obj, _ in jobs[-1])
                    for m, t in ceilings
                )
            ]
        )

    if cfg.get("lean"):
        possible_n = possible([(optimistic(obj), t) for t, obj, w in jobs[1]])
        if not any(optimistic(obj) == 0 for t, obj, w in jobs[1]) and has_cur(st, j, g):
            possible_n = 0
    for sgn in [1, -1]:
        if cfg.get("lean") and sgn < 0:
            possible_n = possible([(n, t) for (sg, n), t in val.items() if sg == 1])
        cap = possible_n if cfg.get("lean") else goal
        prev = (1 if cfg.get("zero_only") else cap + 1) if sgn == 1 else 0
        for tau, obj, w in jobs[sgn][::-1]:
            level = optimistic(obj)
            if level >= prev:
                continue
            if sgn == -1 and cap == 0:
                break
            # A stronger lower bound always implies a weaker one.
            if sgn < 0 and -level > cap:
                level = -cap
            trace = {}
            cert, reason = certif(st, w, obj, level + 1, cfg, trace=trace)
            attempts.append(
                dict(k=tag(j, g), sgn=sgn, t=tau, cost=obj, aim=level, status=reason, **trace)
            )
            if cert is not None:
                approved.append(cert)
                prev = math.floor(Q(cert["upper"]))
                val[(sgn, prev)] = tau
                if sgn > 0 and prev == 0:
                    break
                if sgn < 0 and prev <= -cap:
                    break
    if f.pf and cfg.get("current") and has_cur(st, j, g) and (1, 0) not in val:
        for sgn in [-1, 1]:
            v = f.run(0.02, sgn, current=True)
            label = "short" + tag(j, g)
            if not _record(lp, f, v, label, sgn):
                continue
            obj = v["cost"]
            if obj >= 0 and sgn < 0:
                continue
            if obj > cfg.get("limit", 4) + 1 and sgn > 0:
                continue
            if (
                sgn > 0
                and obj >= 1
                and not any(c["witness"]["kind"] == "current" for c in approved)
            ):
                continue
            w = candidate(f, v, key, sgn)
            w["kind"] = "current"
            level = math.floor(obj + 0.001)
            if cfg.get("short_slack"):
                level = max(level, sgn)
            trace = {}
            cert, reason = certif(st, w, obj, level + 1, cfg, trace=trace)
            attempts.append(
                dict(k=label, sgn=sgn, t=0, cost=obj, aim=level, status=reason, **trace)
            )
            if cert:
                approved.append(cert)
    echo(
        "prefix",
        key,
        "stage",
        st["stage"] + 1,
        "bound",
        val,
        "attempts",
        len(attempts),
        "sec",
        round(time.perf_counter() - t0, 1),
    )
    return approved, lp, attempts


def movement(k, delta=False):
    f = fit
    st = f.st
    cfg = f.cfg
    r = st["known"][k]
    key = (r["j"], r["g"])
    f.focus(key, move=k)
    approved = []
    attempts = []
    lp = []
    dest = len(st["known"]) + k - 1 if delta else k
    name = ("d" if delta else "") + r["name"]
    for sgn in (1, -1):
        v = f.run(0.02, sgn, move=dest)
        if not _record(lp, f, v, name, sgn):
            continue
        obj = v["cost"]
        if obj >= cfg.get("move_goal", 0.975):
            continue
        w = candidate(f, v, [k], sgn)
        if delta:
            w["kind"] = "delta"
        trace = {}
        cert, reason = certif(st, w, obj, 1, cfg, trace=trace)
        attempts.append(dict(k=name, sgn=sgn, t=0, cost=obj, aim=1, status=reason, **trace))
        if cert:
            approved.append(cert)
    if not delta and k in cfg.get("delta_targets", []):
        assert 1 <= k <= len(st["deltas"])
        if Q(st["deltas"][k - 1][0]) < Q(st["deltas"][k - 1][1]):
            A, B, C = movement(k, True)
            approved += A
            lp += B
            attempts += C
    return approved, lp, attempts


def moment(indices):
    f = fit
    r = f.st["known"][indices[0]]
    key = r["j"], r["g"]
    f.focus(key, move=indices[0])
    approved = []
    attempts = []
    lp = []
    for power in [1, 2]:
        for sgn in (1, -1):
            v = f.run(0.02, sgn, move=indices[0], moment=(indices, power))
            label = f"moment{power}_{indices[0]}_{indices[1]}"
            if not _record(lp, f, v, label, sgn):
                continue
            obj = v["cost"]
            goal = 0 if power == 2 and sgn < 0 else 1
            if obj >= goal:
                continue
            w = candidate(f, v, indices, sgn)
            w["kind"] = "moment"
            w["power"] = power
            trace = {}
            cert, reason = certif(f.st, w, obj, goal, f.cfg, trace=trace)
            attempts.append(dict(k=label, sgn=sgn, t=0, cost=obj, aim=goal, status=reason, **trace))
            if cert:
                approved.append(cert)
    echo(
        "moments",
        indices,
        [(p["witness"]["power"], p["witness"]["sgn"], float(Q(p["upper"]))) for p in approved],
    )
    return approved, lp, attempts


def dispatch(d):
    if fit.cfg.get("checkpoint"):
        key = (
            "move" + str(d)
            if isinstance(d, int)
            else "mom" + str(d[1]) + "_" + str(d[2])
            if len(d) == 3
            else "count" + tag(*d)
        )
        path = fit.directory / "pieces" / (key + ".json")
        if path.exists():
            data = read(path)
            assert data["state"] == digest(fit.st) and data["options"] == digest(fit.cfg)
            return data["responses"]
        echo("begin", os.getpid(), fit.st["stage"] + 1, key)
    ans = movement(d) if isinstance(d, int) else moment(d[1:]) if len(d) == 3 else records(d)
    if fit.cfg.get("checkpoint"):
        save(path, dict(state=digest(fit.st), options=digest(fit.cfg), responses=ans))
    return ans


def stage(st, cfg, out):
    global fit
    out.mkdir()
    save(out / "state.json", st)
    save(out / "config.json", cfg)
    if "targets" in cfg:
        requested = resolve(st, cfg["targets"])
        save(out / "targets.json", requested)
    fit = Search(st, cfg)
    fit.directory = out
    if cfg.get("checkpoint"):
        (out / "pieces").mkdir()
    keys = cfg.get("keys", [(j, g) for j in range(cfg.get("jmax", 5) + 1) for g in sectors(st)])
    if fit.pf and "keys" not in cfg:
        keys = fit.group.keys(fit.group.den * cfg.get("jmax", 2))
        if cfg.get("physical"):
            keys = [k for k in keys if k[0] % fit.group.den == 0]
        if cfg.get("twisted"):
            keys = [k for k in keys if k[0] % fit.group.den != 0]
        if cfg.get("current_only"):
            keys = [k for k in keys if has_cur(st, *k)]
    tasks = list(map(tuple, keys))
    if cfg.get("moments"):
        from .moments import pairs

        paired = pairs(st, cfg.get("close_pairs", 0))
        if "moment_pairs" in cfg:
            paired = [tuple(z) for z in cfg["moment_pairs"]]
        if cfg.get("move_twisted"):
            paired = [z for z in paired if st["known"][z[0]]["j"] % fit.group.den]
        tasks += [("m", i, j) for i, j in paired]
    if cfg.get("move", True):
        targets = [
            i for i, r in enumerate(st["known"]) if r.get("stage") or cfg.get("move_seed", False)
        ]
        if cfg.get("freeze_deltas"):
            targets = [
                i for i in targets if i in cfg.get("free_ids", [0]) or st["known"][i].get("stage")
            ]
        if "targets" in cfg:
            targets = requested
        if cfg.get("move_twisted"):
            targets = [i for i in targets if st["known"][i]["j"] % fit.group.den]
        if "move_min" in cfg:
            targets = [
                i
                for i in targets
                if float(Q(st["known"][i]["hi"]) - Q(st["known"][i]["lo"])) > cfg["move_min"]
            ]
        for index in targets:
            if not 0 <= index < len(st["known"]):
                raise ValueError(
                    f"Unknown slot {index} in round {st['stage'] + 1}. A new search can produce different ranks."
                )
        tasks += targets
    if not tasks:
        raise ValueError("No search objectives selected")
    fit.prepare_basis()
    from .api import _environment

    save(
        out / "search.json",
        dict(
            **_environment(),
            workers=workers(),
            state=digest(st),
            options=digest(cfg),
            neutral=fit.basis_status,
            neutral_error=fit.basis_error,
        ),
    )
    echo("jobs", out, len(tasks), "cpus", workers())
    A = []
    B = []
    C = []
    for certs, lps, attempts in par(dispatch, tasks):
        A.extend(certs)
        B.extend(lps)
        C.extend(attempts)
    _annotate(B, C)
    table(out / "sampled.csv", B)
    table(out / "attempts.csv", C)
    if not any(r["lp"] != "failed" for r in B) and tasks:
        raise ArithmeticError(f"No LP candidates {out}")
    save(out / "proved.json", dict(input=digest(st), certs=A))
    if cfg.get("checkpoint"):
        # The complete certified step above supersedes the per-task scratch.
        for p in (out / "pieces").glob("*.json"):
            p.unlink()
        (out / "pieces").rmdir()
    new, changed = update(st, [(a["witness"], a["upper"]) for a in A], cfg.get("exact", True))
    levels = summary(new)
    save(out / "new.json", new)
    table(out / "known.csv", levels)
    echo(
        "result",
        out,
        "proved",
        len(A),
        "of",
        len(C),
        "move",
        len(changed),
        "base",
        len(new["base"]),
        "promote",
        len(new["known"]) - len(st["known"]),
    )
    if new.get("currents"):
        echo("short counts", [r for r in new["currents"] if r["n"]])
    for r in summary(new)[len(st["known"]) :]:
        echo("+", r)
    del fit
    return new
