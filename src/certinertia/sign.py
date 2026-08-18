"""Certified sign decisions on Arb balls."""


class IndeterminateSign(Exception):
    """A ball straddles zero, so its sign is not decided."""

    def __init__(self, ball):
        super().__init__(f"ball straddles zero: {ball}")
        self.ball = ball


def sign(x):
    """Sign of a ball, or IndeterminateSign if it contains zero."""
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise IndeterminateSign(x)
