# Programs for "A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model"

Run every command from the root of the repository. The programs read no data and use no random numbers. The saved outputs in `results/` have the command in their first line. Times are wall times of one run on a desktop computer with Python 3.11.0.

## Verification (`code/certificates/`, standard library only, assertions enabled)

`python3 code/verify.py --jobs 4` runs all twenty (about 8 minutes; `results/verify.txt`). With `--compare` it also compares the outputs with the saved ones. The times below are those of single programs with five running at a time.

| Command | Time | Output | What it supports |
|---|---|---|---|
| `python3 code/certificates/phase_extrema_audit.py` | 8 min | `results/phase_extrema_audit.txt` | Theorem 5: the main bounds again, by a separately written program with 64 return cells and direct sums over the arcs |
| `python3 code/certificates/runenv.py` | 9 min | `results/runenv.txt` | Theorem 5: the joint comparison of all phases and the subdivision of the parameter ranges. Imports `envelope.py`, `phase.py` and `annual.py` |
| `python3 code/certificates/additional_regions.py` | 7 min | `results/additional_regions.txt` | Theorem 5: the other rows of its table, by the program `phase_extrema_audit.py` |
| `python3 code/certificates/sign.py` | 1 s | `results/sign.txt` | Section 7.2: the two derivatives at the stationary benchmark, by the recurrence for the assets |
| `python3 code/certificates/audit_local.py` | 1 s | `results/audit_local.txt` | Section 7.2: the same derivatives from the full system of fourteen linear equations, in exact fractions |
| `python3 code/certificates/cycle.py` | 1 s | `results/cycle.txt` | Theorem 2, the cycle (Section 7.3): contraction on a box, interior savings, zero-saving checks, capital ratio. Imports the interval type of `unique.py` |
| `python3 code/certificates/unique.py` | 2 s | `results/unique.txt` | Theorem 2, stationary uniqueness for gross returns from .01 to .6 (Section 8.3) |
| `python3 code/certificates/twenty_certificate.py` | 1 s | `results/twenty_certificate.txt` | Section 6: the twentyfold example, its incomes, policies and full-rank derivative |
| `python3 code/certificates/amplitudes.py` | 1 s | `results/amplitudes.txt` | Tables 1 and 3: rational enclosures of the rounded entries. Uses the box proved by `cycle.py` |
| `python3 code/certificates/annual.py` | 17 s | `results/annual.txt` | Theorem 3: exact bounds from the aggregate growth restriction |
| `python3 code/certificates/annual_audit.py` | 9 s | `results/annual_audit.txt` | Theorem 3: the same bounds with bisection, directed rounding and other return cells |
| `python3 code/certificates/phase.py` | 2 min | `results/phase.txt` | Theorem 4 and Table 2: the comparison of adjacent phases, with and without a minimum output swing |
| `python3 code/certificates/phase_audit.py` | 12 s | `results/phase_audit.txt` | Theorem 4: the two exclusions of cycles of any size, with 96 return cells |
| `python3 code/certificates/six.py` | 2 s | `results/six.txt` | Section 11.6: the 3,220 integer combinations in `six.json` that exclude the six-year case |
| `python3 code/certificates/Six_matrix_audit.py` | 4 s | `results/Six_matrix_audit.txt` | Section 11.6: rebuilds the same inequalities from values at basis vectors and checks the combinations |
| `python3 code/certificates/capital_output.py` | 76 s | `results/capital_output.txt` | Section 11.7: capital-output ratios at seven and eight years |
| `python3 code/certificates/FourierAudit.py` | 1 s | `results/FourierAudit.txt` | Theorem 6: the numerical constants of the proof |
| `python3 code/certificates/SpellLong.py` | 4 s | `results/SpellLong.txt` | Theorem 7: positivity of the polynomials, through period 110 and in the regions for all periods |
| `python3 code/certificates/Spell38.py` | 2 s | `results/Spell38.txt` | Theorem 8: positivity of the nine polynomials |
| `python3 code/certificates/IndependentSpell.py` | 28 s | `results/IndependentSpell.txt` | Theorems 7 and 8: the coefficients again, by rational interpolation from point values |

`cycle.py` orders the phases high then low; `twenty_certificate.py` orders them low then high. The programs check arithmetic. The reduction of the household problem, the exclusion of returns of .6 and above, the neighborhood arguments and the inequalities behind the annual bounds are written proofs in the paper. Theorem 1 is proved without computation. `python3 code/certificates/six.py --generate` searches for new multipliers and replaces `six.json`; it needs NumPy and SciPy and is not part of the check.

## Run separately (`code/certificates/`, standard library only)

| Command | Time | Output | What it supports |
|---|---|---|---|
| `python3 code/certificates/ratio_duration.py 2.5 9` | 2 min | `results/ratio_duration_9.txt` | Section 12.5: capital-output ratio below 2.5 at period 9 |
| `python3 code/certificates/ratio_duration.py 3 10` | 4 min | `results/ratio_duration_10.txt` | Section 12.5: capital-output ratio below 3 at period 10 |
| `python3 code/certificates/ratio_duration.py 4 11` | 3 min | `results/ratio_duration_11.txt` | Section 12.5: capital-output ratio below 4 at period 11 |
| `python3 code/certificates/ratio_duration.py 5 12` | 2 min | `results/ratio_duration_12.txt` | Section 12.5: capital-output ratio below 5 at period 12 |
| `python3 code/certificates/ratio_second.py` | 22 min | `results/ratio_second.txt` | Section 12.5: the same four exclusions with the method of `runenv.py` |
| `python3 code/certificates/barrier.py` | 1 s | `results/barrier.txt` | Section 12.6: the rational inequalities behind the bounds for every duration |

## Optional (`code/optional/`, versions in `requirements.txt`, part of no proof)

| Command | Time | Output | What it shows |
|---|---|---|---|
| `python3 code/optional/separate_check.py` | 5 s | `results/separate_check.txt` | solves the household problem on a grid without the formula of Section 4 and recomputes the stationary clearing condition, the small cycle and the twentyfold example; compares the limiting equation of Section 5.1 with finite differences |
| `python3 code/optional/Check38.py` | 10 s | `results/Check38.txt` | Theorem 8: the nine polynomials a third time, with the polynomial rings of SymPy |
| `python3 code/optional/ratio.py` | 1 s | `results/ratio.txt` | solves the design equations of Section 5 at small t and compares them with their limits |
| `python3 code/optional/locate.py` | 1 s | `results/locate.txt` | locates the center of the box of Section 7.3 and the inverse derivative at 60 digits |
| `python3 code/optional/second_check.py` | 165 s | `results/second_check.txt` | confirms the limits of Section 5.1 by computer algebra; recomputes the construction of Section 5 at small t, the twentyfold example and the small cycle at 60 digits; repeats the certificate of Section 8.3 outside [.249, .251] with the interval arithmetic of mpmath. For M = 1000 the line at t = .01 prints False: that t is not yet small enough |
| `python3 code/optional/full_support.py` | 10 min | `results/full_support.txt` | mixes the base transition matrix with the uniform distribution at small weights and follows the stationary return and the two-cycle (the numbers under "Limits" in the last section) |
