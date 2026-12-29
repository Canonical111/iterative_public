"""Order provenance for asymmetric pair-moment updates.

The ledger is intentionally absent from JSON. Replay derives it from
validated sector prefixes and each lower count. An arbitrary loaded box
does not establish that the order of its entries is the order of levels.
"""


class RankedState(dict):
    def __init__(self, original):
        super().__init__(original)
        self._labels = {}
        self._counts = {}
        for i in range(1, len(self["known"])):
            self._register(i)

    def _register(self, i):
        row = self["known"][i]
        channel = row["j"], row["g"]
        rank = self._counts.get(channel, 0) + 1
        self._counts[channel] = rank
        self._labels[i] = (row["name"], channel, rank)

    def promote(self, row):
        """Add the next required copy in the specified residual channel."""
        self["known"].append(row)
        self._register(len(self["known"]) - 1)


def require_pair(st, i, j):
    if not isinstance(st, RankedState) or st.get("unranked") or not 0 < i < j < len(st["known"]):
        raise ValueError("Pair needs a prefix in verified rank order")
    ranks = []
    for k in (i, j):
        row = st["known"][k]
        if k not in st._labels:
            raise ValueError("Untracked rank")
        name, channel, rank = st._labels[k]
        if (row["name"], (row["j"], row["g"]), row["n"]) != (name, channel, 1):
            raise ValueError("Rank identity changed")
        ranks.append((channel, rank))
    if ranks[0][0] != ranks[1][0] or ranks[0][1] >= ranks[1][1]:
        raise ValueError("Need increasing ranks in one channel")


def target_key(st, target):
    """Return the (spin numerator, sector, long rank) requested by a plan."""
    from fractions import Fraction

    from .common import symmetry

    if type(target) is not dict or set(target) != {"spin", "sector", "rank"}:
        raise ValueError("A rank target needs a quoted spin, integer sector and positive rank")
    group = symmetry(st)
    g = target["sector"]
    n = target["rank"]
    if type(target["spin"]) is not str or type(g) is not int or type(n) is not int or n < 1:
        raise ValueError("Invalid spin, sector or rank")
    k = Fraction(target["spin"]) * (group.den if group else 1)
    if k.denominator != 1 or k < 0 or not (group.channel(int(k), g) if group else g == 1):
        raise ValueError(f"Invalid channel for {target}")
    return int(k), g, n


def resolve(st, targets):
    """Look up ranks anew every round. Never redirect a missing rank."""
    if not isinstance(st, RankedState) or st.get("unranked"):
        raise ValueError("No verified rank order")
    by_rank = {(*channel, rank): i for i, (_, channel, rank) in st._labels.items()}
    found = []
    for target in targets:
        i = target if type(target) is int else by_rank.get(target_key(st, target))
        if i is None or not 0 <= i < len(st["known"]):
            raise ValueError(
                f"Missing target {target} at the start of round {st['stage'] + 1}. Check the last completed spectrum."
            )
        if i in found:
            raise ValueError(f"Two objectives target slot {i}")
        found.append(i)
    return found
