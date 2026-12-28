# A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model

Tohid Atashbar. Version 1.5, 28 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25672721 (all versions). Version 1.5: https://doi.org/10.5281/zenodo.25722428

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Uniqueness and Dynamics in the Aiyagari Model - Research Series, Paper 1. The series has four papers, all work in progress; for the most recent version of each, check its GitHub repository:

- Paper 1 (this repository): [A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence), https://doi.org/10.5281/zenodo.25672721
- Paper 2: [A Unique Steady State Does Not Determine the Future in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity), https://doi.org/10.5281/zenodo.25672812
- Paper 3: [Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence), https://doi.org/10.5281/zenodo.25672814
- Paper 4: [Uniqueness of Transition Paths in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-transition-paths), https://doi.org/10.5281/zenodo.25695582

## What this is

A paper (`paper/a_unique_steady_state_does_not_guarantee_convergence_in_the_aiyagari_model.pdf`, with its LaTeX source, one file with the reference list inside), the programs that verify its computations (`code/`), and their saved outputs (`results/`).

## The question

Can capital fluctuate permanently when the stationary equilibrium is unique? We construct a four-state Aiyagari economy with a unique stationary equilibrium and a two-cycle in which capital rises by 51.25% and output by 0.30%. Paper 3 of the series certifies a second cycle in the same economy, with a 53.94% capital increase. This economy thus has one stationary equilibrium and at least two distinct endogenous cycles. A unique steady state and a capital ratio above 1.5 coexist under small changes in primitives, including full support of the earnings process. A separate construction attains any prescribed capital ratio. All examples use extreme parameters and are not calibrations. For annual discount factors of .94 to .99, risk aversion of 1 to 5, capital shares of .25 to .40 and depreciation of .04 to .12, a nonconstant cycle takes at least seven years. A 1% output swing requires at least eleven. At Aiyagari's benchmark discount factor, capital share and depreciation, these lower bounds rise to thirteen and eighteen years. The annual bounds hold for any finite, irreducible and aperiodic earnings chain with a stationary labor distribution, when households cannot borrow. They also apply when capital approaches a nonconstant periodic pattern. Longer cycles in the annual range remain an open question. The proofs for the four-state economy and for the annual bounds are computer-assisted. This is Paper 1 of the series "Uniqueness and Dynamics in the Aiyagari Model", which has four papers; the footnote on page 1 lists them with their repositories. The paper has not yet been peer reviewed.

## Results and their status

1. **One steady state and at least two cycles in the same economy (Theorem 10, Section 15, with Proposition 3 of Paper 3).** A four-state economy has a unique stationary competitive equilibrium and a two-cycle in which capital rises by 51.25%, output by 0.30% and consumption by 9.90%. The two properties hold together, with a capital ratio above 1.5, on a neighborhood that includes economies with strictly positive transition probabilities; no numerical radius is given. Paper 3 of the series certifies a second two-cycle of the same economy, with a capital increase of 53.94%. The economy therefore has at least two distinct endogenous cycles. The discount factor is .16, the capital share 1/138, risk aversion 3 and depreciation complete: extreme parameters, not a calibration. *Computer-assisted: exact rational computations together with written proofs of the household reduction, the exclusion of high returns and the extension to a neighborhood.*
2. **Prescribed amplitude (Theorem 1).** For every M > 1 there is a five-state economy with a competitive two-cycle whose capital stocks are 1 and M. A cycle persists under small changes of the primitives, including changes that give every labor transition positive probability. *Proved, without numerical computation.*
3. **Unique steady state and a cycle (Theorem 2).** Each economy in an open set of five-state economies has a unique stationary competitive equilibrium and a nonconstant two-cycle. In the base economy the stationary gross return is 1/4 and the capital ratio of the cycle lies between 1.00638 and 1.00639. *Computer-assisted: exact finite computations in outward-rounded integer arithmetic, together with written proofs of the household reduction, the exclusion of high returns and the extension to an open set.*
4. **Twentyfold example (Section 6).** Capital alternates between 1 and 20, consumption rises by 12.16% and output by 0.15%. *Computer-assisted.*
5. **Optimality and persistence (Lemmas 1 and 2).** Sufficient checks for household optimality against every feasible plan, and persistence of the cycle in nearby economies. *Proved.*
6. **Lower bounds on the length of a cycle at annual parameters (Theorems 3 to 5).** *Computer-assisted: written proofs of the inequalities and exact finite computations.* The main bounds, for every finite, irreducible and aperiodic earnings chain with a stationary labor distribution, when households cannot borrow:

   | Annual parameters | Any nonconstant cycle | A cycle with a 1% output swing |
   |---|---|---|
   | discount factor .94 to .99, risk aversion 1 to 5, capital share .25 to .40, depreciation .04 to .12 | at least 7 years | at least 11 years |
   | in addition discount factor at least .96, capital share at least .36, depreciation at most .08 | at least 13 years | at least 18 years |

   At seven years the output swing is below 0.25% and at eight years below 0.5%. The paper does not show that a cycle of the bounding length exists.
7. **Bounds for every duration (Section 12.6).** Coarse upper bounds on the output and capital ratios of an annual cycle of any length. *Proved.*
8. **Paths that approach a cycle (Proposition 1).** If capital converges by phase to a nonconstant periodic pattern with positive values, the joint distributions converge too, and the bounds of item 6 hold for the limit. *Proved, given Theorems 3 to 5.*
9. **Local results for deterministic saving spells (Theorems 6 to 8).** In economies whose labor states form deterministic saving spells, with zero wealth at the start of each spell, there is no nonconstant periodic equilibrium of period 2 to 110 near a steady state with positive net return, and of no fixed period when risk aversion is at most 3.8 or in six further parameter regions. The neighborhood may depend on the period. *Theorem 6: proved. Theorems 7 and 8: computer-assisted.*
10. **Random earnings during a saving spell (Theorem 9, Sections 13.3 and 13.4).** The local exclusion of nonconstant periodic equilibria holds, for each fixed period and with one neighborhood for all periods, when each spell is a tree of at most six dates whose endings all have the same depth. This class contains no economy at the annual benchmark (discount factor .96, capital share .36, depreciation .08). In that class a path whose capital stays close to the steady state converges to it. *Proved; the constants are evaluated in rational arithmetic.*
11. **Restrictions at every duration and return tests (Sections 14.6 to 14.8).** With logarithmic utility and annual parameters, output swings of at least 1% that are slow relative to their size are excluded at every duration. Two tests of the earnings process show, when they are met, that a stationary equilibrium has a negative net return and that every cycle has a phase with a negative net return. *Proved; the applications of the tests are computer-assisted.*

## What is known and is used as such

The model is that of Aiyagari (1994). A unique steady state together with a two-cycle was known in the deterministic Ramsey model with a borrowing constraint and unequal discount factors (Becker, 1980; Becker and Foias, 1987), in an exchange economy with uninsurable endowment risk (Calvet, 2001) and, from numerical calculations, in a production economy with uninsurable productivity risk (Angeletos and Calvet, 2005). The result here is for the Aiyagari model, with common CRRA preferences, Cobb-Douglas production and idiosyncratic labor risk. Endogenous fluctuations were also known in other related economies: Bewley (1986), as described by Huggett (1995), and Sorger (1994). Huggett (1995, 1997) has nonmonotone transitions in the one-sector model with idiosyncratic shocks. Multiple steady states are studied by Acikgoz (2018), Walsh and Young (2024), Walsh (arXiv 2609.03730, 2026), Liu and Tian (https://doi.org/10.5281/zenodo.25034754, 2026) and the author's earlier text (https://github.com/tatashbar/aiyagari-positive-return-multiplicity, https://doi.org/10.5281/zenodo.25306843). Those results concern how many constant prices clear the market. The range of two to eight years that motivates the annual comparisons is the one that Baxter and King (1999) recommend for annual data; their definition of the business cycle is six to 32 quarters.

## Limits

The existence results hold in classes of economies with four or five earnings states. The examples use steep discounting, high risk aversion, depreciation of 99% or more, very small capital shares and negative net returns. They are counterexamples, not calibrations. In the four-state economy the discount factor is .16 and the capital share 1/138. Its first cycle moves capital by 51.25% and output by 0.30% only, so the capital response does not measure the output response. In the five-state economy of Theorem 2 the cycle is small: capital differs by about 0.64% between the phases. Computation indicates that the neighborhood of that economy is also extremely small in the direction of strictly positive transition matrices. In a floating-point computation, which is part of no proof, we give the uniform distribution a small weight in every row of the base transition matrix and hold the other parameters fixed. At weight 2e-20 the cycle is still there, with a capital ratio of about 1.0045. At weight 5e-20 we found no cycle. With relative risk aversion near 8.6, even a tiny probability of a sudden move to the state with the lowest earnings changes saving. The four-state economy is less sensitive, but its neighborhood is also very small in this direction. In the same kind of floating-point computation, at weight 1e-10 both of its cycles are still there, with capital ratios of about 1.521 and 1.539. The two ratios approach each other as the weight rises, and at weight 3e-10 we found neither cycle. The annual bounds are lower bounds on the length of an exact cycle, or of a limiting cycle that capital approaches, inside the stated parameter ranges. They need not be sharp, and they do not restrict other nonperiodic paths. The restrictions of Section 14.6 on the speed of output changes hold for logarithmic utility in the annual range and exclude no period. The return tests of Sections 14.7 and 14.8 concern the stationary net return and the lowest return on a cycle, for earnings processes that meet the conditions stated there. They do not exclude cycles whose lowest return is below the bound. Whether a nonconstant cycle exists anywhere in the annual range remains open. The paper excludes short cycles there and gives no example of a longer one. Under the full annual assumptions a nonconstant cycle of seven to ten years is not excluded when its output amplitude is below the stated bounds, and a swing of 1% is not excluded from eleven years on. For the constructed cycles it remains open whether they attract equilibrium paths from other initial distributions, and whether such cycles occur with positive net returns at both phases. Whether the four-state economy has more than two cycles is not settled. The local results of Section 13 leave open distant cycles, and random earnings transitions outside the two classes of trees treated there. No bound is given for the size of the open sets in Theorems 1, 2 and 10 or of the neighborhoods in Section 13. Stationary uniqueness is not established for the twentyfold example or for the economies of Theorem 1.

## How to check

Python 3.11 or newer with assertions enabled, and the compiler `g++` with C++17 for seven of the programs. One program for the four-state economy and one supplementary check need SymPy (`requirements.txt`); all other checks use the standard library only. From the root of the repository:

    python3 code/verify.py --jobs 4

It runs 37 programs in `code/certificates/` and 11 runs in `code/four_state/`, in about 20 minutes, and stops at a failed assertion. `--part four_state` runs only the checks of the four-state economy (under a minute). `--compare` also compares the outputs with the saved ones in `results/`, and `--record` writes them there. The programs for Sections 12.5 and 12.6 (`ratio_duration.py`, `ratio_second.py`, `barrier.py`) are run separately. The programs in `code/optional/` need NumPy, SciPy, SymPy and mpmath and support no proof. `code/README.md` describes every program. To rebuild the paper, run `pdflatex a_unique_steady_state_does_not_guarantee_convergence_in_the_aiyagari_model.tex` three times in `paper/`.

## How this work was carried out

The results, proofs and programs of this paper were developed with the assistance of AI tools, along with the author's Economic Modeling Studio, under the author's direction. The author is responsible for the content and for any errors.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Changes from Version 1.3

Version 1.2 added Section 15 with Theorem 10 (the four-state economy), Section 14 (higher lower bounds for a 1% output swing, restrictions at every duration and tests for the sign of the stationary return) and Sections 13.3 and 13.4 with Theorem 9 (random earnings during a saving spell). Version 1.3 names Paper 4 of the series and changes nothing else. Version 1.4 corrects sentences on cited work (Angeletos and Calvet, 2005; Baxter and King, 1999; Aiyagari, 1994) and brings the sentences on Paper 4 in line with its Version 1.1. No theorem, proof, number or program changed. Version 1.5 shortens the section on how the work was carried out. No result, proof or program changed.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model.* Version 1.5, 28 December 2026. Zenodo. https://doi.org/10.5281/zenodo.25672721 (all versions); https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
