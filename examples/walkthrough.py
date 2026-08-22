"""
certinertia walkthrough
=======================

Four questions about a real symmetric matrix, answered with proof:

  1. is H positive definite
  2. how many eigenvalues lie below a threshold
  3. where is the smallest eigenvalue, to 45 digits
  4. what happens when floating point gets it wrong

Run:  python examples/walkthrough.py
"""

import numpy as np
from flint import ctx, arb, arb_mat

from certinertia import inertia, count_below, IndeterminateSign

ctx.prec = 300


def tridiagonal(n):
    """2 on the diagonal, -1 beside it. Eigenvalues 2 - 2cos(k*pi/(n+1))."""
    H = arb_mat(n, n)
    for i in range(n):
        H[i, i] = arb(2)
        if i + 1 < n:
            H[i, i + 1] = arb(-1)
            H[i + 1, i] = arb(-1)
    return H


def count_below_safe(H, g, tries=6):
    """count_below, stepping off the spectrum if g lands on an eigenvalue.

    H - g*I is exactly singular when g is an eigenvalue, and a singular
    matrix cannot be certified. The shift is nudged downward by an irrational
    amount, which keeps the strictly-below semantics: an eigenvalue equal to g
    is excluded, as count_below already promises.
    """
    nudge = arb(2).sqrt() * arb(10) ** -40
    for k in range(tries):
        try:
            return count_below(H, g)
        except IndeterminateSign:
            g = g - nudge * (k + 1)
    raise IndeterminateSign("could not shift g off the spectrum")


def locate(H, k, lo, hi, steps=200):
    """Bracket the k-th smallest eigenvalue of H by bisection on count_below."""
    lo, hi = arb(lo), arb(hi)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if count_below_safe(H, mid) >= k:
            hi = mid
        else:
            lo = mid
    return lo, hi


def main():
    n = 8
    H = tridiagonal(n)

    print("1. definiteness")
    pos, neg, zero = inertia(H)
    print(f"   In(H) = ({pos}, {neg}, {zero})")
    print(f"   positive definite: {neg == 0 and zero == 0}")
    print("   no eigenvalue was computed; the signs are read off the pivots")

    print("\n2. eigenvalues below a threshold")
    for g in [0.2, 0.5, 1.0, 2.0, 3.5]:
        print(f"   g = {g:<5} -> {count_below_safe(H, arb(g))}")
    print("   g = 1.0 is itself an eigenvalue; count_below_safe steps just below it")

    print("\n3. locating the smallest eigenvalue")
    lo, hi = locate(H, k=1, lo=0, hi=4, steps=200)
    exact = 2 - 2 * (arb.pi() / (n + 1)).cos()
    print(f"   lambda_1     = {lo.str(45)}")
    print(f"   2-2cos(pi/9) = {exact.str(45)}")
    print(f"   bracket contains the closed form: "
          f"{bool(lo <= exact) and bool(exact <= hi)}")

    print("\n4. where floating point fails silently")
    eps = arb(2) ** -80
    A = arb_mat([[1, 1], [1, 1 + eps]])        # det = eps > 0, both positive
    print(f"   certinertia:    {inertia(A)}")

    Ad = np.array([[1.0, 1.0], [1.0, 1.0 + 2.0 ** -80]])
    w = np.linalg.eigvalsh(Ad)
    print(f"   numpy eigvalsh: {w}")
    print(f"   numpy reports n_pos = {int((w > 0).sum())}, "
          f"n_zero = {int((w == 0).sum())}")
    print("   there is no zero eigenvalue: det = 2^-80 > 0 and trace > 0")

    print("\n5. the documented refusal")
    try:
        inertia(arb_mat([[1, 1], [1, 1]]))
    except IndeterminateSign as e:
        print(f"   singular matrix -> IndeterminateSign: {e}")
    print("   it refuses rather than inventing an answer")


if __name__ == "__main__":
    main()
