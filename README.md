# A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model

Tohid Atashbar. Version 1.0, 26 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25672721 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25672722

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Uniqueness and Dynamics in the Aiyagari Model - Research Series, Paper 1. The series has three papers, all work in progress; for the most recent version of each, check its GitHub repository:

- Paper 1 (this repository): [A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence), https://doi.org/10.5281/zenodo.25672721
- Paper 2: [A Unique Steady State Does Not Determine the Future in the Aiyagari Model](https://github.com/tatashbar/aiyagari-unique-steady-state-dynamic-multiplicity), https://doi.org/10.5281/zenodo.25672812
- Paper 3: [Stationary Uniqueness, Dynamic Determinacy, and Global Convergence in the Aiyagari Model](https://github.com/tatashbar/aiyagari-uniqueness-determinacy-convergence), https://doi.org/10.5281/zenodo.25672814

## What this is

A paper (`paper/a_unique_steady_state_does_not_guarantee_convergence_in_the_aiyagari_model.pdf`, with its LaTeX source, one file with the reference list inside), the programs that verify its computations (`code/`), and their saved outputs (`results/`).

## The question

Can capital fluctuate forever when the economy has a unique steady state and faces no aggregate shocks? We construct an Aiyagari economy in which capital and the joint distribution of wealth and labor productivity repeat every two dates. A computer-assisted proof establishes that the same economy has exactly one stationary competitive equilibrium. Both properties persist on an open set that includes strictly positive transition matrices. Households share CRRA preferences, save in a continuous asset, and face an aperiodic labor process whose cross-sectional distribution never changes. The timing of returns changes the cost of financing a predictable decline in earnings. Saving by households entering that decline sustains the anticipated price sequence. A separate analytical construction delivers any prescribed capital ratio above one. In one example, capital rises twentyfold and consumption rises by 12.16%, while output rises by only 0.15%. The examples use steep discounting and negative net returns. Whether comparable cycles occur under empirically plausible parameters remains open. This is Paper 1 of the series "Uniqueness and Dynamics in the Aiyagari Model", which has three papers; the footnote on page 1 lists them with their repositories. The paper has not yet been peer reviewed.

## Results and their status

1. **Prescribed amplitude (Theorem 1).** For every M > 1 there is a five-state economy with a competitive two-cycle whose capital stocks are 1 and M. A cycle persists under small changes of the primitives, including changes that give every labor transition positive probability. *Proved, without numerical computation.*
2. **Unique steady state and a cycle (Theorem 2).** Each economy in an open set of five-state economies has a unique stationary competitive equilibrium and a nonconstant two-cycle. In the base economy the stationary gross return is 1/4 and the capital ratio of the cycle lies between 1.00638 and 1.00639. *Computer-assisted: exact finite computations in outward-rounded integer arithmetic, together with written proofs of the household reduction, the exclusion of high returns and the extension to an open set.*
3. **Twentyfold example (Section 6).** Capital alternates between 1 and 20, consumption rises by 12.16% and output by 0.15%. *Computer-assisted.*
4. **Optimality and persistence (Lemmas 1 and 2).** Sufficient checks for household optimality against every feasible plan, and persistence of the cycle in nearby economies. *Proved.*

## What is known and is used as such

The model is that of Aiyagari (1994). A unique steady state together with a two-cycle was known in the deterministic Ramsey model with a borrowing constraint and unequal discount factors (Becker, 1980; Becker and Foias, 1987) and in an exchange economy with uninsurable endowment risk (Calvet, 2001). The result here is for the Aiyagari model, with common CRRA preferences, Cobb-Douglas production and idiosyncratic labor risk. Endogenous fluctuations were also known in other related economies: Bewley (1986), as described by Huggett (1995), Sorger (1994), and Angeletos and Calvet (2005). Huggett (1995, 1997) has nonmonotone transitions in the one-sector model with idiosyncratic shocks. Multiple steady states are studied by Acikgoz (2018), Walsh and Young (2024), Walsh (arXiv 2609.03730, 2026), Liu and Tian (https://doi.org/10.5281/zenodo.25034754, 2026) and the author's earlier text (https://github.com/tatashbar/aiyagari-positive-return-multiplicity, https://doi.org/10.5281/zenodo.25306843). Those results concern how many constant prices clear the market.

## Limits

The results establish existence in a five-state class of economies. The examples use steep discounting, high risk aversion, 99% depreciation, very small capital shares and negative net returns. They are counterexamples, not calibrations. The cycle with a unique steady state is small: capital differs by about 0.64% between the phases. Computation indicates that its neighborhood is also extremely small in the direction of strictly positive transition matrices. In a floating-point computation, which is part of no proof, we give the uniform distribution a small weight in every row of the base transition matrix and hold the other parameters fixed. At weight 2e-20 the cycle is still there, with a capital ratio of about 1.0045. At weight 5e-20 we found no cycle. With relative risk aversion near 8.6, even a tiny probability of a sudden move to the state with the lowest earnings changes saving. Whether such cycles occur with positive net returns at both phases, and whether the cycles constructed here attract equilibrium paths from other initial distributions, remains open. Stationary uniqueness is not established for the twentyfold example or for the economies of Theorem 1.

## How to check

Python 3.9 or newer with assertions enabled; only the standard library is needed. From the root of the repository:

    python3 code/verify.py

It runs six checks in a few seconds and stops at a failed assertion. `python3 code/verify.py --record` also writes the outputs to `results/`. The programs in `code/optional/` need NumPy, SciPy, SymPy and mpmath (`requirements.txt`) and support no proof. `code/README.md` describes every program. To rebuild the paper, run `pdflatex a_unique_steady_state_does_not_guarantee_convergence_in_the_aiyagari_model.tex` three times in `paper/`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of three AI systems, Astra 6.3 (OpenAI), Claude Fable 5.2 and Claude Opus 5.6 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the programs and the first version of the text were obtained with Astra 6.3. The programs were then run again, and the proofs and the text were checked separately, with the Claude systems. The six verification programs gave the saved outputs. Every proof was derived again, and separately written programs recomputed the two examples and the derivatives and repeated the exclusion of other stationary returns outside [.249, .251] in interval arithmetic. These checks changed no theorem and no number. They led to three corrections of the text: the earlier results on cycles with a unique steady state in two neighboring models are now stated, the questions answered by the other two papers are no longer listed as unanswered, and the small size of the neighborhood of Theorem 2 is reported under "Limits" in the paper. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *A Unique Steady State Does Not Guarantee Convergence in the Aiyagari Model.* Version 1.0, 26 December 2026. Zenodo. https://doi.org/10.5281/zenodo.25672721 (all versions); https://github.com/tatashbar/aiyagari-unique-steady-state-no-convergence.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
