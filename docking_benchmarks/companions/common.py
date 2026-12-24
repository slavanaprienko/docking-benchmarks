"""Panel preparation checks shared by the companion sets."""


class Exclude(ValueError):
    """A prespecified case-level exclusion, recorded in the full selection ledger."""


def require(condition, reason):
    if not condition:
        raise Exclude(reason)
