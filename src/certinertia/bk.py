"""Certified inertia by Bunch-Kaufman factorisation."""

from flint import arb_mat

from .block2 import inertia2
from .pivot import choose_pivot
from .sign import sign as _sign


def _swap(A, i, j):
    """Symmetric permutation exchanging indices i and j."""
    if i == j:
        return A
    n = A.nrows()
    B = arb_mat(A)
    for k in range(n):
        B[i, k], B[j, k] = A[j, k], A[i, k]
    for k in range(n):
        B[k, i], B[k, j] = B[k, j], B[k, i]
    return B


def _schur1(A):
    """Schur complement after a 1x1 pivot."""
    m = A.nrows()
    d = A[0, 0]
    w = [A[i, 0] / d for i in range(1, m)]
    S = arb_mat(m - 1, m - 1)
    for i in range(1, m):
        wi = w[i - 1]
        for j in range(i, m):
            s = A[i, j] - wi * A[0, j]
            S[i - 1, j - 1] = s
            S[j - 1, i - 1] = s
    return S


def _schur2(A):
    """Schur complement after a 2x2 pivot."""
    m = A.nrows()
    a = A[0, 0]
    b = A[1, 0]
    c = A[1, 1]
    det = a * c - b * b
    P = []
    for i in range(2, m):
        u = A[i, 0]
        v = A[i, 1]
        P.append(((u * c - v * b) / det, (v * a - u * b) / det))
    S = arb_mat(m - 2, m - 2)
    for i in range(2, m):
        p, q = P[i - 2]
        for j in range(i, m):
            s = A[i, j] - p * A[j, 0] - q * A[j, 1]
            S[i - 2, j - 2] = s
            S[j - 2, i - 2] = s
    return S


def _factor(A):
    """Accumulate (n_pos, n_neg) over the factorisation of A."""
    pos = 0
    neg = 0
    while A.nrows() > 0:
        size, r = choose_pivot(A)
        if size == 1:
            A = _swap(A, 0, r)
            if _sign(A[0, 0]) > 0:
                pos += 1
            else:
                neg += 1
            A = _schur1(A)
        else:
            A = _swap(A, 1, r)
            p, q = inertia2(A[0, 0], A[1, 0], A[1, 1])
            pos += p
            neg += q
            A = _schur2(A)
    return pos, neg


def inertia_bk(H):
    """Inertia of symmetric H as (n_pos, n_neg, n_zero).

    Every divisor is signed before use, so no Schur update divides by a
    ball containing zero.
    """
    n = H.nrows()
    if H.ncols() != n:
        raise ValueError("matrix must be square")
    for i in range(n):
        for j in range(i):
            if not (H[i, j] - H[j, i]).contains(0):
                raise ValueError("matrix must be symmetric")
    pos, neg = _factor(arb_mat(H))
    return (pos, neg, n - pos - neg)


def count_below(H, g):
    """Eigenvalues of symmetric H strictly below g.

    The shift leaves H symmetric, so the symmetry check is not repeated.
    """
    n = H.nrows()
    S = arb_mat(H)
    for i in range(n):
        S[i, i] = H[i, i] - g
    return _factor(S)[1]
