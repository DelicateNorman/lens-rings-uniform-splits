# Varying a three-plane lens through a limiting image ring

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Paper](proof.pdf) · [Text](proof.md) · [Research record](log.md) · [Selected technical excerpts](actions.jsonl)

This partial solution to [PC-90311](https://github.com/OpenRSI-Foundation/physics-commons/issues/2879) concerns three collinear planes with two positive point masses apiece. For each split all retained parameters may vary in an arbitrary compact subset of the admissible set. No image ring is excluded.

| Small coupling | Uniform upper bound | Upper bound on approach to a ring |
|---|---:|---:|
| Second row | 155 | 135 |
| Third row | 159 | 155 |

Only the first entry 155 is claimed sharp. The right column assumes convergence to admissible limiting data. In the third row split at least one real image of the limiting last binary must be a ring target of the preceding pair for that column. The unrestricted sharp counts remain open here.

## Checks

The proofs use no numerical computation. The following diagnostics use Python and SymPy, tested with Python 3.12.3 and SymPy 1.14.0. Keep assertions enabled.

~~~sh
python3 -m pip install sympy==1.14.0
python3 -B algebra.py
python3 -B boundary.py
python3 -B orders.py
python3 -B final_binary.py
~~~

Compare the combined output with [check_output.txt](check_output.txt).

- [algebra.py](algebra.py) checks both normal derivatives using the opposite differentiation variable, the coupling term, the sheet expansion and the tuned Möbius branch.
- [boundary.py](boundary.py) checks the two exceptional boundary charts. The cubic test solves the implicit power series directly at 18 rational specializations.
- [orders.py](orders.py) compares 96 local-order predictions with exact resultants. It includes repeated factors, ramification and signed poles. It is a test on local polynomial models.
- [final_binary.py](final_binary.py) checks the cubic at a triple image, the coupling contribution by direct substitution and the fiber totals for the other split.

The scripts include incorrect variants to check that the affected identities fail. They do not certify compactness, the general local lengths or the completeness of either geometric proof.

## Build

Run [rebuild.sh](rebuild.sh) with a POSIX shell, Pandoc, TeX Live with newtx, latexmk, Python and Poppler. The script builds proof.pdf from proof.md and leaves intermediate files in a build directory.
