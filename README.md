# certinertia

[![tests](https://github.com/uiuliiana/certinertia/actions/workflows/tests.yml/badge.svg)](https://github.com/uiuliiana/certinertia/actions/workflows/tests.yml)

Certified inertia and eigenvalue counting for real symmetric matrices,
in Arb ball arithmetic through python-flint.

A floating-point inertia comes with unknown error. This one is proved,
or refused.

## Install

```
pip install certinertia
```

## Use

```python
from flint import arb, arb_mat
from certinertia import inertia, count_below

H = arb_mat([[2, 1], [1, 2]])

inertia(H)              # (2, 0, 0)
count_below(H, arb(2))  # 1
```

Precision is raised automatically until the signs are decided. Bisecting
on count_below localises an eigenvalue to any accuracy.

## Method

Bunch-Kaufman with alpha = (1 + sqrt(17)) / 8. A zero or small diagonal
entry takes a 2x2 pivot rather than a division by something near zero.
Sylvester's law reads the eigenvalue signs off the pivot signs.

Comparisons are made on balls. Undecided ones fall through to the 2x2
pivot. An undecided pivot sign triggers a retry at double precision.

## Limits

Singular matrices cannot be certified. A zero eigenvalue and an
arbitrarily small one are the same ball, so escalation never reaches a
decision and IndeterminateSign is raised at max_prec.

Localisation is unaffected, since the shift is chosen off the spectrum.

## Licence

MIT.
