# Programs for "A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model"

Run every command from the root of the repository. The programs read no data and use no random numbers. The saved outputs in `results/` have the command in their first line. Times are wall times of one run on a desktop computer with Python 3.11.0.

## Verification (`code/certificates/`, standard library only, assertions enabled)

`python3 code/verify.py` runs all six (about 4 seconds in total; `results/verify.txt`).

| Command | Time | Output | What it supports |
|---|---|---|---|
| `python3 code/certificates/sign.py` | 1 s | `results/sign.txt` | Section 7.2: the two derivatives at the stationary benchmark, by the recurrence for the assets |
| `python3 code/certificates/audit_local.py` | 1 s | `results/audit_local.txt` | Section 7.2: the same derivatives from the full system of fourteen linear equations, in exact fractions |
| `python3 code/certificates/cycle.py` | 1 s | `results/cycle.txt` | Theorem 2, the cycle (Section 7.3): contraction on a box, interior savings, zero-saving checks, capital ratio. Imports the interval type of `unique.py` |
| `python3 code/certificates/unique.py` | 2 s | `results/unique.txt` | Theorem 2, stationary uniqueness for gross returns from .01 to .6 (Section 8.3) |
| `python3 code/certificates/twenty_certificate.py` | 1 s | `results/twenty_certificate.txt` | Section 6: the twentyfold example, its incomes, policies and full-rank derivative |
| `python3 code/certificates/amplitudes.py` | 1 s | `results/amplitudes.txt` | Tables 1 and 2: rational enclosures of the rounded entries. Uses the box proved by `cycle.py` |

`cycle.py` orders the phases high then low; `twenty_certificate.py` orders them low then high. The programs check arithmetic. The reduction of the household problem, the exclusion of returns of .6 and above, and the neighborhood arguments are written proofs in the paper. Theorem 1 is proved without computation.

## Optional (`code/optional/`, versions in `requirements.txt`, part of no proof)

| Command | Time | Output | What it shows |
|---|---|---|---|
| `python3 code/optional/separate_check.py` | 5 s | `results/separate_check.txt` | solves the household problem on a grid without the formula of Section 4 and recomputes the stationary clearing condition, the small cycle and the twentyfold example; compares the limiting equation of Section 5.1 with finite differences |
| `python3 code/optional/ratio.py` | 1 s | `results/ratio.txt` | solves the design equations of Section 5 at small t and compares them with their limits |
| `python3 code/optional/locate.py` | 1 s | `results/locate.txt` | locates the center of the box of Section 7.3 and the inverse derivative at 60 digits |
| `python3 code/optional/second_check.py` | 165 s | `results/second_check.txt` | confirms the limits of Section 5.1 by computer algebra; recomputes the construction of Section 5 at small t, the twentyfold example and the small cycle at 60 digits; repeats the certificate of Section 8.3 outside [.249, .251] with the interval arithmetic of mpmath. For M = 1000 the line at t = .01 prints False: that t is not yet small enough |
| `python3 code/optional/full_support.py` | 10 min | `results/full_support.txt` | mixes the base transition matrix with the uniform distribution at small weights and follows the stationary return and the two-cycle (the numbers under "Limits" in the last section) |
