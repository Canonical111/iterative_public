"""Conditional interval bounds for two-dimensional modular bootstrap."""

if not __debug__:
    raise RuntimeError(
        "The arithmetic checker needs Python assertions. Remove -O or PYTHONOPTIMIZE."
    )

__version__ = "0.2.1"
from .api import ReplayError, run, verify

__all__ = ["run", "verify", "ReplayError"]
