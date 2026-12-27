# A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model

Tohid Atashbar. Version 1.1, 26 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25672721 (all versions). Version 1.1: https://doi.org/10.5281/zenodo.25674522

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Uniqueness and Dynamics in the Aiyagari Model - Research Series, Paper 1. The series has three papers, all work in progress; for the most recent version of each, check its GitHub repository:

- Paper 1 (this repository): [A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence), https://doi.org/10.5281/zenodo.25672721
- Paper 2: [A Unique Steady State Does Not Determine the Future in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity), https://doi.org/10.5281/zenodo.25672812
- Paper 3: [Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence), https://doi.org/10.5281/zenodo.25672814

## What this is

A paper (`paper/a_unique_steady_state_does_not_guarantee_convergence_in_the_aiyagari_model.pdf`, with its LaTeX source, one file with the reference list inside), the programs that verify its computations (`code/`), and their saved outputs (`results/`).

## The question

How quickly can the Aiyagari economy cycle without aggregate shocks? One five-state economy has both a unique stationary equilibrium and a robust two-cycle. A separate construction attains any prescribed ratio of peak to trough capital. Both use extreme parameters. For annual discount factors of .94 to .99, risk aversion of 1 to 5, capital shares of .25 to .40 and depreciation of .04 to .12, we give a computer-assisted proof that a nonconstant cycle takes at least seven years. A 1% output swing requires at least nine. At Aiyagari's benchmark discount factor, capital share and depreciation, these lower bounds rise to thirteen and fifteen years. The bounds hold for any finite, irreducible and aperiodic earnings chain with a stationary labor distribution, when households cannot borrow. They also apply when capital approaches a nonconstant periodic pattern. Longer cycles in the annual range remain an open question. This is Paper 1 of the series "Uniqueness and Dynamics in the Aiyagari Model", which has three papers; the footnote on page 1 lists them with their repositories. The paper has not yet been peer reviewed.

## Results and their status

1. **Prescribed amplitude (Theorem 1).** For every M > 1 there is a five-state economy with a competitive two-cycle whose capital stocks are 1 and M. A cycle persists under small changes of the primitives, including changes that give every labor transition positive probability. *Proved, without numerical computation.*
2. **Unique steady state and a cycle (Theorem 2).** Each economy in an open set of five-state economies has a unique stationary competitive equilibrium and a nonconstant two-cycle. In the base economy the stationary gross return is 1/4 and the capital ratio of the cycle lies between 1.00638 and 1.00639. *Computer-assisted: exact finite computations in outward-rounded integer arithmetic, together with written proofs of the household reduction, the exclusion of high returns and the extension to an open set.*
3. **Twentyfold example (Section 6).** Capital alternates between 1 and 20, consumption rises by 12.16% and output by 0.15%. *Computer-assisted.*
4. **Optimality and persistence (Lemmas 1 and 2).** Sufficient checks for household optimality against every feasible plan, and persistence of the cycle in nearby economies. *Proved.*
5. **Lower bounds on the length of a cycle at annual parameters (Theorems 3 to 5).** *Computer-assisted: written proofs of the inequalities and exact finite computations.* The main bounds, for every finite, irreducible and aperiodic earnings chain with a stationary labor distribution, when households cannot borrow:

   | Annual parameters | Any nonconstant cycle | A cycle with a 1% output swing |
   |---|---|---|
   | discount factor .94 to .99, risk aversion 1 to 5, capital share .25 to .40, depreciation .04 to .12 | at least 7 years | at least 9 years |
   | in addition discount factor at least .96, capital share at least .36, depreciation at most .08 | at least 13 years | at least 15 years |

   At seven years the output swing is below 0.25%. The paper does not show that a cycle of the bounding length exists.
6. **Bounds for every duration (Section 12.6).** Coarse upper bounds on the output and capital ratios of an annual cycle of any length. *Proved.*
7. **Paths that approach a cycle (Proposition 1).** If capital converges by phase to a nonconstant periodic pattern with positive values, the joint distributions converge too, and the bounds of item 5 hold for the limit. *Proved, given Theorems 3 to 5.*
8. **Local results for deterministic saving spells (Theorems 6 to 8).** In economies whose labor states form deterministic saving spells, with zero wealth at the start of each spell, there is no nonconstant periodic equilibrium of period 2 to 110 near a steady state with positive net return, and of no fixed period when risk aversion is at most 3.8 or in six further parameter regions. The neighborhood may depend on the period. *Theorem 6: proved. Theorems 7 and 8: computer-assisted.*

## What is known and is used as such

The model is that of Aiyagari (1994). A unique steady state together with a two-cycle was known in the deterministic Ramsey model with a borrowing constraint and unequal discount factors (Becker, 1980; Becker and Foias, 1987) and in an exchange economy with uninsurable endowment risk (Calvet, 2001). The result here is for the Aiyagari model, with common CRRA preferences, Cobb-Douglas production and idiosyncratic labor risk. Endogenous fluctuations were also known in other related economies: Bewley (1986), as described by Huggett (1995), Sorger (1994), and Angeletos and Calvet (2005). Huggett (1995, 1997) has nonmonotone transitions in the one-sector model with idiosyncratic shocks. Multiple steady states are studied by Acikgoz (2018), Walsh and Young (2024), Walsh (arXiv 2609.03730, 2026), Liu and Tian (https://doi.org/10.5281/zenodo.25034754, 2026) and the author's earlier text (https://github.com/tatashbar/aiyagari-positive-return-multiplicity, https://doi.org/10.5281/zenodo.25306843). Those results concern how many constant prices clear the market. The frequency range of two to eight years that motivates the annual comparisons is that of Baxter and King (1995).

## Limits

The existence results hold in a five-state class of economies. The examples use steep discounting, high risk aversion, 99% depreciation, very small capital shares and negative net returns. They are counterexamples, not calibrations. The cycle with a unique steady state is small: capital differs by about 0.64% between the phases. Computation indicates that its neighborhood is also extremely small in the direction of strictly positive transition matrices. In a floating-point computation, which is part of no proof, we give the uniform distribution a small weight in every row of the base transition matrix and hold the other parameters fixed. At weight 2e-20 the cycle is still there, with a capital ratio of about 1.0045. At weight 5e-20 we found no cycle. With relative risk aversion near 8.6, even a tiny probability of a sudden move to the state with the lowest earnings changes saving. The annual bounds are lower bounds on the length of an exact cycle, or of a limiting cycle that capital approaches, inside the stated parameter ranges. They need not be sharp, and they do not restrict other nonperiodic paths. Whether a nonconstant cycle exists anywhere in the annual range remains open. The paper excludes short cycles there and gives no example of a longer one. Under the full annual assumptions a nonconstant cycle of seven or eight years is not excluded when its output amplitude is below the stated bounds, and a swing of 1% is not excluded from nine years on. For the constructed cycles it remains open whether they attract equilibrium paths from other initial distributions, and whether such cycles occur with positive net returns at both phases. The local results of Section 13 leave open distant cycles and random earnings transitions during a saving spell. No bound is given for the size of the open sets in Theorems 1 and 2 or of the neighborhoods in Section 13. Stationary uniqueness is not established for the twentyfold example or for the economies of Theorem 1.

## How to check

Python 3.9 or newer with assertions enabled; only the standard library is needed. From the root of the repository:

    python3 code/verify.py --jobs 4

It runs twenty checks in about 8 minutes and stops at a failed assertion. `--compare` also compares the outputs with the saved ones in `results/`, and `--record` writes them there. The six checks of Theorem 2 and of the two examples take a few seconds and can be run one by one. The programs for Sections 12.5 and 12.6 (`ratio_duration.py`, `ratio_second.py`, `barrier.py`) are run separately. The programs in `code/optional/` need NumPy, SciPy, SymPy and mpmath (`requirements.txt`) and support no proof. `code/README.md` describes every program. To rebuild the paper, run `pdflatex a_unique_steady_state_does_not_guarantee_convergence_in_the_aiyagari_model.tex` three times in `paper/`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of three AI systems, Astra 6.3 (OpenAI), Claude Fable 5.2 and Claude Opus 5.6 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the programs and the first version of the text were obtained with Astra 6.3. The programs were then run again with the Claude systems and gave the saved outputs. For Theorems 1 and 2 every proof was also derived again with the Claude systems, and separately written programs recomputed the two examples and the derivatives and repeated the exclusion of other stationary returns outside [.249, .251] in interval arithmetic. These checks changed no theorem and no number. They led to three corrections of the text in Version 1.0: the earlier results on cycles with a unique steady state in two neighboring models are stated, the questions answered by the other two papers are not listed as unanswered, and the small size of the neighborhood of Theorem 2 is reported under "Limits" in the paper. For Theorems 3 to 5, 7 and 8 the main computations are repeated by second programs with different subdivisions or a different method. The proofs of the statements added in Version 1.1 were derived again with the Claude systems. For Theorems 6 to 8 this check corrected the linearized market-clearing condition, and the proofs and the programs of Theorems 7 and 8 were changed accordingly; the three statements are the same. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Changes from Version 1.0

Sections 10 to 13 are new: lower bounds on the length of a cycle at annual parameters (Theorems 3 to 5), their extension to paths on which capital approaches a cycle (Proposition 1), and local results for economies with deterministic saving spells (Theorems 6 to 8). The abstract, the introduction and Section 14 are rewritten to include them. Theorems 1 and 2, their proofs and their numbers are unchanged. The old Table 2 is now Table 3. The programs for the new results and their outputs are added.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model.* Version 1.1, 26 December 2026. Zenodo. https://doi.org/10.5281/zenodo.25672721 (all versions); https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
