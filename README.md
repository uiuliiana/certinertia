# certinertia

[![tests](https://github.com/uiuliiana/certinertia/actions/workflows/tests.yml/badge.svg)](https://github.com/uiuliiana/certinertia/actions/workflows/tests.yml)

Certified inertia and eigenvalue counting for real symmetric matrices,
in Arb ball arithmetic through python-flint.

A floating-point inertia comes with unknown error. This one is proved,
or refused.

## Install

```
pip install git+https://github.com/uiuliiana/certinertia.git
```

Requires python-flint 0.9 or later. A PyPI release will follow at v0.2.0.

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

## Example

`examples/walkthrough.py` answers four questions about an 8x8 matrix whose
spectrum is known in closed form: definiteness, a count below a threshold,
the smallest eigenvalue to 45 digits, and a 2x2 case where numpy reports a
zero eigenvalue that is not there.

The example also needs numpy, which certinertia itself does not require.

```
python examples/walkthrough.py
```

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

This applies to count_below when the threshold is itself an eigenvalue,
since H - g*I is then singular. Shift g off the spectrum; see
count_below_safe in the example.

## Licence

MIT.
