"""Public search and arithmetic replay entry points."""

import csv
import sys
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from functools import wraps
from hashlib import sha256
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from . import __version__
from .common import digest, par, read, save, table, vac
from .ranks import resolve
from .spec import validate_plan
from .update import sector_role, summary, update
from .witness import Contradiction, witness


class ReplayError(ValueError):
    """A recorded run did not certify the claimed sequence of states."""


def _same(x, y, msg):
    if digest(x) != digest(y):
        raise ReplayError(msg)


def _verifier():
    """Fingerprint Python sources and the runtime that checks the bounds."""
    src = Path(__file__).parent
    return digest({p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(src.glob("*.py"))})


def _highspy_version():
    try:
        return version("highspy")
    except PackageNotFoundError:
        return None


def _environment():
    """Record the search build and load without recording host or account names."""
    import os
    import platform

    try:
        model = next(
            (
                line.partition(":")[2].strip()
                for line in Path("/proc/cpuinfo").read_text().splitlines()
                if line.startswith("model name")
            ),
            "",
        )
    except OSError:
        model = platform.processor()
    return dict(
        package=__version__,
        source_sha256=_verifier(),
        python=sys.version.split()[0],
        highspy_version=_highspy_version(),
        flint=version("python-flint"),
        numpy_version=version("numpy"),
        scipy_version=version("scipy"),
        arch=platform.machine(),
        cpu_model=model,
        load_average=os.getloadavg() if hasattr(os, "getloadavg") else None,
    )


def _row(s, nproofs):
    lo, hi = vac(s)

    def show(x, upper=False):
        with localcontext() as ctx:
            ctx.prec = 28
            ctx.rounding = ROUND_CEILING if upper else ROUND_FLOOR
            return str(Decimal(x.numerator) / Decimal(x.denominator))

    roles = [sector_role(s, r["g"]) for r in s["known"][1:]]
    bulk = len(roles) - roles.count("defect")
    return dict(
        status="outer",
        reason="",
        bulk_slots=bulk,
        defect_slots=roles.count("defect"),
        parent_slots=bulk - roles.count("gauged") if s.get("family") == "zpair" else "",
        gauged_slots=bulk - roles.count("parent") if s.get("family") == "zpair" else "",
        round=s["stage"],
        c_min=show(1 - 12 * hi),
        c_max=show(1 - 12 * lo, True),
        width=show(12 * (hi - lo), True),
        slots=len(s["known"]) - 1,
        witnesses=nproofs,
        state_digest=digest(s),
    )


def _select(plan, through):
    start, opts = validate_plan(plan)
    if through is None:
        through = len(opts)
    if type(through) is not int or not 1 <= through <= len(opts):
        raise ValueError(f"through must be between 1 and {len(opts)}")
    return start, opts[:through], {**plan, "rounds": plan["rounds"][:through]}


def _precision(bits, opts):
    if type(bits) is not int or bits < 704:
        raise ValueError("Replay requires at least 704 bits")
    return max([bits] + [max(o.get("bits", 0), 4 * max(o["li"], o["lr"]) + 160) for o in opts])


def _terminal(state, data, error):
    return dict(
        round=state["stage"] + 1, input=digest(state), proved=digest(data), reason=str(error)
    )


def _restore_precision(fn):
    @wraps(fn)
    def wrapped(*args, **kwargs):
        from flint import ctx

        saved = ctx.prec
        try:
            return fn(*args, **kwargs)
        finally:
            ctx.prec = saved

    return wrapped


@_restore_precision
def run(
    plan: dict | str | Path,
    output: str | Path,
    *,
    through: int | None = None,
    bits: int = 704,
    from_run: str | Path | None = None,
    after: int | None = None,
):
    """Search from scratch or reuse completed rounds after a full prefix check.

    Output always goes in a new directory. Only a verified sequence of
    completed rounds is imported. Individual optimizer checkpoints are ignored.
    """
    from shutil import copyfile

    from .grow import stage

    if not isinstance(plan, dict):
        plan = read(plan)
    state, opts, plan = _select(plan, through)
    bits = _precision(bits, opts)
    if (from_run is None) != (after is None):
        raise ValueError("Provide both from_run and after")
    if after is not None:
        if type(after) is not int or not 1 <= after < len(opts):
            raise ValueError(
                "after must identify a completed round before the last requested round"
            )
        prior = Path(from_run)
        _, state = _checked(prior, plan, bits, after, after)
        if state is None:
            raise ReplayError("Cannot extend a contradictory run")
    root = Path(output)
    root.mkdir(parents=True, exist_ok=False)
    save(root / "plan.json", plan)
    save(root / "start.json", _select(plan, None)[0])
    for n in range(1, (after or 0) + 1):
        d = root / f"{n:02d}"
        d.mkdir()
        for filename in (
            "config.json",
            "state.json",
            "targets.json",
            "proved.json",
            "new.json",
            "search.json",
        ):
            source = prior / d.name / filename
            if source.exists():
                copyfile(source, d / filename)
    for n, o in enumerate(opts, 1):
        if n <= (after or 0):
            continue
        path = root / f"{n:02d}"
        try:
            state = stage(state, o, path)
        except Contradiction as err:
            record = read(path / "proved.json")
            save(root / "contradiction.json", _terminal(state, record, err))
            break
    else:
        save(root / "final.json", state)
    rows, verified = _checked(root, plan, bits, None, None)
    table(root / "rounds.csv", rows)
    if verified is not None:
        table(root / "spectrum.csv", summary(verified))
    return rows


def _options(root, n, plan, expected, internal):
    """Bind every explicit setting, but use saved implicit optimizer defaults."""
    recorded = read(root / f"{n:02d}" / "config.json")
    if type(recorded) is not dict:
        raise ReplayError("Missing search configuration")
    # Legacy plans predate these two proposal policies. Missing flags must
    # never opt an older batch into a policy it could not have used.
    actual = {"hybrid_repair": False, "reuse_basis": False} | recorded
    for source in (plan, expected):
        if source is None:
            continue
        settings = source.get("common", {}) | source["rounds"][n - 1]
        for key, value in settings.items():
            if key not in actual:
                raise ReplayError(f"Round {n} missing {key}")
            _same(actual[key], value, f"Round {n} differs at {key}")
    # An implicit difference that could affect a proof or state transition
    # must never be silently ignored.
    for k in ("li", "lr", "exact"):
        _same(recorded[k], internal[k], f"Round {n} mismatch in {k}")
    return recorded


def _checked(root, against, bits, through, expect_rounds):
    try:
        return _replay(root, against, bits, through, expect_rounds)
    except ReplayError:
        raise
    except (
        AssertionError,
        ValueError,
        ArithmeticError,
        IndexError,
        KeyError,
        TypeError,
        RuntimeError,
        OSError,
    ) as err:
        raise ReplayError(
            f"Invalid replay input or arithmetic error ({type(err).__name__}) {err}"
        ) from err


def _replay(root, against, bits, through, expect_rounds):
    from .alternative import test

    stored = read(root / "plan.json")
    state, opts, plan = _select(stored, through)
    terminal_path = root / "contradiction.json"
    terminal = read(terminal_path) if terminal_path.exists() and through is None else None
    if terminal is not None:
        n = terminal["round"]
        if type(n) is not int or not 1 <= n <= len(opts) or (root / "final.json").exists():
            raise ReplayError("Inconsistent terminal claim")
        opts = opts[:n]
    if expect_rounds is not None and (type(expect_rounds) is not int or expect_rounds != len(opts)):
        raise ReplayError(f"Expected {expect_rounds} rounds, found {len(opts)}")
    if against is not None:
        if not isinstance(against, dict):
            against = read(against)
        if len(against["rounds"]) < len(opts):
            raise ReplayError("The comparison plan is shorter than the requested replay")
        start, expected, _ = _select(against, len(opts))
        _same(state, start, "Unexpected initial assumptions")
        for n, (saved, requested) in enumerate(zip(opts, expected, strict=True), 1):
            for k in ("li", "lr", "exact"):
                _same(saved[k], requested[k], f"Unexpected {k} at round {n}")
    names = {p.name for p in root.iterdir() if p.is_dir() and p.name.isdecimal()}
    need = {f"{n:02d}" for n in range(1, len(opts) + 1)}
    if names != need if through is None else not need <= names:
        raise ReplayError("The round directories do not match the plan")
    _same(state, read(root / "start.json"), "Start differs from the physical inputs")
    bits = _precision(bits, opts)
    meta = dict(
        bits=bits,
        verifier_sha256=_verifier(),
        highspy_version=_highspy_version(),
        package=__version__,
        python=sys.version.split()[0],
        flint=version("python-flint"),
        numpy_version=version("numpy"),
        scipy_version=version("scipy"),
        plan_sha256=digest(plan),
    )
    rows = [
        _row(state, 0)
        | meta
        | dict(input_sha256=digest(state), options_sha256="", proved_sha256="")
    ]
    for n, cfg in enumerate(opts, 1):
        p = root / f"{n:02d}"
        recorded = _options(root, n, plan, against, cfg)
        if "targets" in recorded:
            positions = resolve(state, recorded["targets"])
            if (p / "targets.json").is_file():
                _same(positions, read(p / "targets.json"), f"Round {n} rank lookup changed")
        if (p / "state.json").is_file():
            _same(state, read(p / "state.json"), f"Round {n} input differs")
        data = read(p / "proved.json")
        if data["input"] != digest(state):
            raise ReplayError(f"Round {n} has the wrong input digest")
        items = data["certs"]
        if not isinstance(items, list):
            raise ReplayError("Expected a list of witnesses")
        for index, item in enumerate(items):
            w = item["witness"]
            try:
                witness(state, w)
                if type(item["upper"]) is not str:
                    raise ValueError("Expected a quoted rational bound")
                if w["orders"] != [cfg["li"], cfg["lr"]]:
                    raise ValueError("Wrong derivative orders")
            except (KeyError, TypeError, ValueError, ArithmeticError) as err:
                raise ReplayError(f"Round {n}, witness {index} is malformed. {err}") from err
        try:
            par(test, [(state, item, bits) for item in items])
        except (
            AssertionError,
            ValueError,
            ArithmeticError,
            IndexError,
            KeyError,
            TypeError,
            RuntimeError,
        ) as err:
            raise ReplayError(f"Round {n} failed arithmetic replay. {err}") from err
        ids = dict(
            input_sha256=data["input"], options_sha256=digest(recorded), proved_sha256=digest(data)
        )
        try:
            new, _ = update(state, [(x["witness"], x["upper"]) for x in items], cfg["exact"])
            summary(new)
        except Contradiction as err:
            claim = _terminal(state, data, err)
            if terminal is None or n != len(opts) or (p / "new.json").exists():
                raise ReplayError(f"Unexpected empty intersection in round {n}. {err}") from err
            _same(terminal, claim, "Contradiction record changed")
            entry = {k: "" for k in rows[0]}
            entry.update(round=n, status="contradiction", reason=str(err), witnesses=len(items))
            rows.append(entry | meta | ids)
            return rows, None
        state = new
        _same(state, read(p / "new.json"), f"Round {n} state differs after replay")
        rows.append(_row(state, len(items)) | meta | ids)
    if terminal is not None:
        raise ReplayError("Contradiction was not reproduced")
    if through is None:
        _same(state, read(root / "final.json"), "Final state differs after replay")
    return rows, state


@_restore_precision
def verify(
    folder: str | Path,
    *,
    against: dict | str | Path | None = None,
    bits: int = 704,
    receipt: str | Path | None = None,
    expect_rounds: int | None = None,
    through: int | None = None,
    export: str | Path | None = None,
):
    """Reconstruct and check a full run or an explicitly requested prefix.

    The verifier disregards display tables. Set export to write fresh tables.
    Arithmetic replay uses no LP or archived spectrum. The optional comparison
    checks the stated physical assumptions and all explicit search options.
    """
    rows, state = _checked(Path(folder), against, bits, through, expect_rounds)
    if receipt is not None:
        with Path(receipt).open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    if export is not None:
        out = Path(export)
        out.mkdir(parents=True, exist_ok=False)
        table(out / "rounds.csv", rows)
        if state is not None:
            table(out / "spectrum.csv", summary(state))
    return rows
