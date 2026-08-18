"""Bunch-Kaufman pivot selection on balls."""

from flint import arb


def bk_alpha():
    """The Bunch-Kaufman threshold (1 + sqrt(17)) / 8."""
    return (arb(1) + arb(17).sqrt()) / 8


def _ge_certain(x, y):
    """True only when the balls prove x >= y."""
    return x >= y


def choose_pivot(A):
    """Pivot for the leading block of A, as (size, r).

    Size is 1 or 2; r is the row to bring into position 0. An undecided
    comparison takes the 2x2 pivot.
    """
    n = A.nrows()
    if n == 1:
        return (1, 0)

    alpha = bk_alpha()

    omega1 = arb(0)
    r = 1
    for i in range(1, n):
        v = abs(A[i, 0])
        if _ge_certain(v, omega1):
            omega1 = v
            r = i

    a00 = abs(A[0, 0])
    if _ge_certain(a00, alpha * omega1):
        return (1, 0)

    omega_r = arb(0)
    for i in range(n):
        if i != r:
            v = abs(A[i, r])
            if _ge_certain(v, omega_r):
                omega_r = v

    if _ge_certain(a00 * omega_r, alpha * omega1 * omega1):
        return (1, 0)

    if _ge_certain(abs(A[r, r]), alpha * omega_r):
        return (1, r)

    return (2, r)
