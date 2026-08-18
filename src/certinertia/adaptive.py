"""Precision escalation around the fixed-precision routines."""

from flint import ctx

from .bk import count_below as _count_below
from .bk import inertia_bk as _inertia
from .sign import IndeterminateSign


def _escalate(f, args, prec, max_prec):
    saved = ctx.prec
    p = saved if prec is None else prec
    last = None
    try:
        while True:
            ctx.prec = p
            try:
                return f(*args)
            except IndeterminateSign as e:
                rad = e.ball.rad()
                if p >= max_prec or (last is not None and rad >= last):
                    raise
                last = rad
                p = 2 * p
    finally:
        ctx.prec = saved


def inertia(H, prec=None, max_prec=100000):
    """Inertia of symmetric H as (n_pos, n_neg, n_zero).

    Doubles the working precision while that narrows the undecided ball.
    A singular H, or one whose entries are themselves too wide, raises
    IndeterminateSign instead of escalating to no purpose.
    """
    return _escalate(_inertia, (H,), prec, max_prec)


def count_below(H, g, prec=None, max_prec=100000):
    """Eigenvalues of symmetric H strictly below g."""
    return _escalate(_count_below, (H, g), prec, max_prec)
