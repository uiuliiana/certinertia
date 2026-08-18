import random

import pytest
from flint import arb, arb_mat, ctx

from certinertia import IndeterminateSign, count_below, inertia
from certinertia.block2 import inertia2
from certinertia.pivot import bk_alpha, choose_pivot
from certinertia.sign import sign


def test_sign():
    assert sign(arb(3)) == 1
    assert sign(arb(-3)) == -1
    with pytest.raises(IndeterminateSign):
        sign(arb(0))


def test_alpha():
    assert (8 * bk_alpha() - 1 - arb(17).sqrt()).contains(0)


def test_block2():
    assert inertia2(arb(0), arb(1), arb(0)) == (1, 1)
    assert inertia2(arb(2), arb(1), arb(2)) == (2, 0)
    assert inertia2(arb(-2), arb(1), arb(-2)) == (0, 2)


def test_pivot_choice():
    assert choose_pivot(arb_mat([[5, 0], [0, 7]])) == (1, 0)
    assert choose_pivot(arb_mat([[0, 1], [1, 0]])) == (2, 1)


def test_known_spectra():
    assert inertia(arb_mat([[3, 0, 0], [0, -1, 0], [0, 0, 5]])) == (2, 1, 0)
    assert inertia(arb_mat([[2, 1], [1, 2]])) == (2, 0, 0)
    assert inertia(arb_mat([[-4, 1], [1, -3]])) == (0, 2, 0)
    assert inertia(arb_mat([[4, 1, 0], [1, 3, 1], [0, 1, 2]])) == (3, 0, 0)


def test_zero_diagonal():
    assert inertia(arb_mat([[0, 1], [1, 0]])) == (1, 1, 0)
    M = arb_mat([[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]])
    assert inertia(M) == (2, 2, 0)


def test_escalation_from_low_precision():
    H = arb_mat([[4, 1, 0], [1, 3, 1], [0, 1, 2]])
    assert inertia(H, prec=8) == (3, 0, 0)


def test_singular_is_refused():
    M = arb_mat([[0, 1, 0], [1, 0, 1], [0, 1, 0]])
    with pytest.raises(IndeterminateSign):
        inertia(M, max_prec=512)


def test_nonsymmetric_is_rejected():
    with pytest.raises(ValueError):
        inertia(arb_mat([[1, 2], [3, 4]]))


def test_count_below():
    B = arb_mat([[2, 1], [1, 2]])
    assert count_below(B, arb(0)) == 0
    assert count_below(B, arb("3/2")) == 1
    assert count_below(B, arb(4)) == 2


def _unimodular(n, rng):
    U = [[int(i == j) for j in range(n)] for i in range(n)]
    for _ in range(3 * n):
        i, j = rng.sample(range(n), 2)
        k = rng.choice([-2, -1, 1, 2])
        for c in range(n):
            U[i][c] += k * U[j][c]
    return U


def _congruent(U, d):
    n = len(d)
    return [[sum(U[k][i] * d[k] * U[k][j] for k in range(n))
             for j in range(n)] for i in range(n)]


def test_congruence_preserves_inertia():
    """U^T D U has the inertia of D for any unimodular U."""
    rng = random.Random(1)
    for _ in range(200):
        n = rng.randint(2, 7)
        d = [rng.choice([-3, -1, 1, 2, 5]) for _ in range(n)]
        H = arb_mat(_congruent(_unimodular(n, rng), d))
        pos = sum(x > 0 for x in d)
        assert inertia(H) == (pos, n - pos, 0)


def test_perturbation_below_double_resolution():
    """[[1, 1], [1, 1 + 2**-80]] is positive definite; double precision loses it."""
    saved = ctx.prec
    ctx.prec = 200
    try:
        H = arb_mat([[arb(1), arb(1)], [arb(1), arb(1) + arb(2) ** -80]])
    finally:
        ctx.prec = saved
    assert inertia(H, prec=200) == (2, 0, 0)
