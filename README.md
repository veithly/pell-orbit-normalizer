# Pell orbit normalizer

Balance an algebraic integer on a totally positive real-quadratic
unit orbit. All comparisons are exact integer operations: no numerical
square roots, logarithms, or floating-point tolerances in the solver.

```python
from pell_orbit import balance

# (4 + 2√2) * (3 + 2√2)⁻¹ = 4 − 2√2
assert balance(2, 4, 2, 3, 2) == (4, -2, -1)
```

Input `balance(d, a, b, u, v)` represents x=a+b√d and the supplied
unit ε=u+v√d>1 of norm 1. It returns balanced coordinates and a
signed exponent k. The half-open interval ε⁻¹ ≤ x/conj(x) < ε
selects exactly one representative for the supplied unit. The tool
does not find fundamental units, factor norms, or assume all
algebraic integers of the field lie in Z[√d].

Doubling and binary search find the exponent, with repeated squaring
for unit powers. Python 3.8+, standard library only.
Run `python3 -B -m unittest -v`.
