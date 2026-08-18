"""Inertia of a symmetric 2x2 block."""

from .sign import sign as _sign


def inertia2(a, b, c):
    """Inertia of [[a, b], [b, c]] as (n_pos, n_neg).

    The determinant is the product of the eigenvalues, so det < 0 gives
    one of each sign. When det > 0 the block cannot have a zero diagonal,
    and both eigenvalues take the sign of a.
    """
    det = a * c - b * b
    if _sign(det) < 0:
        return (1, 1)
    if _sign(a) > 0:
        return (2, 0)
    return (0, 2)
