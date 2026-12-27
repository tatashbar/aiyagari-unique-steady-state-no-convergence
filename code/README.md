# Programs for "A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model"

Run every command from the root of the repository. Seven programs compile a small C++ kernel through `kernel.py` and need `g++` with C++17. The programs read no data and use no random numbers. The saved outputs in `results/` have the command in their first line. Times are wall times of one run on a desktop computer with Python 3.11.0. The times of the twenty programs carried over from Version 1.1 are those measured then.

## Verification (`code/certificates/`, standard library only, assertions enabled)

`python3 code/verify.py --jobs 4` runs these 37 programs and the 11 runs of `code/four_state/` (about 20 minutes; `results/verify.txt`). With `--compare` it also compares the outputs with the saved ones, and `--part` selects one of the two groups. The times below are those of programs run several at a time.

| Command | Time | Output | What it supports |
|---|---|---|---|
| `python3 code/certificates/phase_extrema_audit.py` | 8 min | `results/phase_extrema_audit.txt` | Theorem 5: the main bounds again, by a separately written program with 64 return cells and direct sums over the arcs |
| `python3 code/certificates/runenv.py` | 9 min | `results/runenv.txt` | Theorem 5: the joint comparison of all phases and the subdivision of the parameter ranges. Imports `envelope.py`, `phase.py` and `annual.py` |
| `python3 code/certificates/additional_regions.py` | 7 min | `results/additional_regions.txt` | Theorem 5: exclusions in smaller parameter ranges that Section 14 uses for its table, by the program `phase_extrema_audit.py` |
| `python3 code/certificates/sign.py` | 1 s | `results/sign.txt` | Section 7.2: the two derivatives at the stationary benchmark, by the recurrence for the assets |
| `python3 code/certificates/audit_local.py` | 1 s | `results/audit_local.txt` | Section 7.2: the same derivatives from the full system of fourteen linear equations, in exact fractions |
| `python3 code/certificates/cycle.py` | 1 s | `results/cycle.txt` | Theorem 2, the cycle (Section 7.3): contraction on a box, interior savings, zero-saving checks, capital ratio. Imports the interval type of `unique.py` |
| `python3 code/certificates/unique.py` | 2 s | `results/unique.txt` | Theorem 2, stationary uniqueness for gross returns from .01 to .6 (Section 8.3) |
| `python3 code/certificates/twenty_certificate.py` | 1 s | `results/twenty_certificate.txt` | Section 6: the twentyfold example, its incomes, policies and full-rank derivative |
| `python3 code/certificates/amplitudes.py` | 1 s | `results/amplitudes.txt` | Tables 1 and 3 (five-state rows): rational enclosures of the rounded entries. Uses the box proved by `cycle.py` |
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
| `python3 code/certificates/lag.py` | 1 min | `results/lag.txt` | Theorem 5, Section 14.5: nine years. C++ kernel `profile.cpp` |
| `python3 code/certificates/further.py` | 3 min | `results/further.txt` | Theorem 5, Section 14.5: eight years at 0.5%, and the rows for ten to twelve years. C++ kernel |
| `python3 code/certificates/moving.py` | 12 min | `results/moving.txt` | Theorem 5, Section 14.5: ten years in the remaining box. C++ kernel `moving.cpp` |
| `python3 code/certificates/duration.py` | 5 min | `results/duration.txt` | Theorem 5, Section 14.5: thirteen, fifteen and sixteen years. C++ kernel |
| `python3 code/certificates/seventeen.py` | 11 min | `results/seventeen.txt` | Theorem 5, Section 14.5: seventeen years. C++ kernel |
| `python3 code/certificates/check5.py` | 2 min | `results/check5.txt` | repeats the runs of `lag.py` with other arithmetic. C++ kernel |
| `python3 code/certificates/check10.py` | 12 min | `results/check10.txt` | repeats the runs of `moving.py` with other arithmetic. C++ kernel |
| `python3 code/certificates/sixcheck.py` | 1 s | `results/sixcheck.txt` | Theorem 9, Section 13.4: the constants of the proof |
| `python3 code/certificates/long4.py` | 1 s | `results/long4.txt` | Section 14.6: the rational constants of the restrictions at every duration |
| `python3 code/certificates/slowcheck.py` | 2 s | `results/slowcheck.txt` | Section 14.6: the exclusion of slow output swings with logarithmic utility |
| `python3 code/certificates/order.py` | 1 s | `results/order.txt` | Section 14.6: the comparison of orders used there |
| `python3 code/certificates/weighted.py` | 2 s | `results/weighted.txt` | Section 14.7: the return test with the transition matrix. Reads `weighted.json` |
| `python3 code/certificates/weighted_audit.py` | 2 s | `results/weighted_audit.txt` | Section 14.7: the same test by a separately written program |
| `python3 code/certificates/persist.py` | 3 s | `results/persist.txt` | Section 14.7: the test for persistent earnings. Reads `persist.json` |
| `python3 code/certificates/newton_persist.py` | 3 s | `results/newton_persist.txt` | Section 14.7: the same inequalities by another method |
| `python3 code/certificates/predictor.py` | 4 s | `results/predictor.txt` | Section 14.8: the test with one earnings predictor |
| `python3 code/certificates/predcheck.py` | 1 s | `results/predcheck.txt` | Section 14.8: the same test by a separately written program |

`cycle.py` orders the phases high then low; `twenty_certificate.py` orders them low then high. The programs check arithmetic. The reduction of the household problem, the exclusion of returns of .6 and above, the neighborhood arguments and the inequalities behind the annual bounds are written proofs in the paper. Theorem 1 is proved without computation. `python3 code/certificates/six.py --generate` searches for new multipliers and replaces `six.json`; it needs NumPy and SciPy and is not part of the check.

## The four-state economy (`code/four_state/`, exact rational and interval arithmetic)

All eleven runs together take under a minute (`python3 code/verify.py --part four_state`).

| Command | Output | What it supports |
|---|---|---|
| `python3 code/four_state/first_cycle/verify_finite_cycle.py --self-test` | `results/four_state_verify_finite_cycle_self_test.txt` | the verifier on a stationary example and on four wrong inputs |
| `python3 code/four_state/first_cycle/verify_finite_cycle.py code/four_state/first_cycle/exact_spell_large_independent.json --summary` | `results/four_state_verify_finite_cycle.txt` | Theorem 10, the cycle: budgets, Euler conditions and market clearing in exact fractions |
| `python3 code/four_state/first_cycle/rebuild_main_certificate.py` | `results/four_state_rebuild_main_certificate.txt` | Theorem 10: builds the exact data of the economy again and compares every entry |
| `python3 code/four_state/first_cycle/exact_spell_jacobian.py code/four_state/first_cycle/exact_spell_large_independent.json` | `results/four_state_exact_spell_jacobian.txt` | Theorem 10: the derivative of the two-price system has full rank |
| `python3 code/four_state/first_cycle/exact_stationary_uniqueness.py code/four_state/first_cycle/exact_spell_large_independent.json` | `results/four_state_exact_stationary_uniqueness.txt` | Theorem 10: exactly one stationary price. Needs SymPy |
| `python3 code/four_state/partition_check/independent_large_cycle_audit.py` | `results/four_state_independent_large_cycle_audit.txt` | Theorem 10: the cycle again, by a separately written program |
| `python3 code/four_state/partition_check/stationary_partition_descartes.py` | `results/four_state_stationary_partition_descartes.txt` | Theorem 10: the stationary count again, by another method |
| `python3 code/four_state/stationary_check/stationary_unique_large.py` | `results/four_state_stationary_unique_large.txt` | Theorem 10: the stationary count a third time |
| `python3 code/four_state/sign_check/spell_sign_audit.py` | `results/four_state_spell_sign_audit.txt` | derivative signs in a related family with small cycles; supports no statement of the paper. Needs SymPy |
| `python3 code/four_state/four.py` | `results/four_state_four.txt` | Table 3, last row, and the enclosures of the determinant used for persistence and counting |
| `python3 code/four_state/second.py` | `results/four_state_second.txt` | the second cycle, with a capital increase of 53.94%: repeats the computation of Proposition 3 of Paper 3 |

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
| `python3 code/optional/full_support_four.py` | 1 min | `results/full_support_four.txt` | needs NumPy; mixes the four-state transition matrix with the uniform distribution at small weights and follows the two cycles and the stationary return (the numbers on the four-state economy under "Limits" in the last section); supports no proof |
