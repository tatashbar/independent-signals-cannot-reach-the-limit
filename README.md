# When Independent Signals Cannot Reach the Limit

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25108505 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25108506 .

## What this is

A paper (`paper/independent_signals.pdf`, with its LaTeX source `paper/independent_signals.tex`) and the
programs that check its rational examples, finite instances of its constructions and an interval enclosure, with
their saved outputs.

- `paper/`: the paper and its source.
- `code/`: five Python programs, one C++ program with a Python version of the same computation, and `README.md`,
  which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

A designer who sees the payoff state sends private messages to the players of a binary-action coordination game,
and the players coordinate in the least equilibrium. Can every outcome that conditionally independent private
messages approach also be reached by conditionally independent messages? And if not, what does reaching it cost,
in labels, in dependence, in public information and in designer value?

## What is in the paper

1. Non-closedness from independence (Theorem 1). In an open family of two-player, two-state games in which the
   actors have opposite favorable states, a target law is a limit of finite independent designs but is reached by
   no independent design, even with standard Borel signals. Each player needs order eps^(-1/2) labels for total
   variation error eps. Correlated private signals reach the target exactly. A rational game and target are given.
2. A sharp threshold (Theorem 2). On the other side of the payoff threshold, three labels per player reproduce
   every finite independent design.
3. The price of a fixed alphabet (Theorem 3). With K labels per player and exact implementation, the least
   dependence of the messages is of order K^-4, the least informative seed cost of order K^-2 and the least seed
   entropy of order K^-2 log K; a binary seed attains these orders.
4. One public bit (Proposition 4). A public bit, followed by private signals independent given the announcement
   and the state, reaches the short targets of Theorem 1 exactly.
5. Designer value (Theorem 5 and Lemma 6). For one rational designer payoff, the best values with independent,
   public-plus-independent and correlated signals are W_ind = 7/5, 1.40434901 < W_pub <= 29/20 - 1/3000, and
   W_corr = 29/20; none is attained. Each actor needs order eps^(-1/2) labels in the independent regime and order
   log(1/eps) with correlation. Under Claim R of Section 7.3, which is not proved (an outline is given), also
   W_pub < 1.40434902, and order eps^(-1/2) labels suffice in the public regime.
6. Three players (Section 8). A three-player game shows the same gap and the same K^-2 rate through a coercive
   control inequality.

## What is known and is used as such

Morris, Oyama and Takahashi (2024) already note that the set of outcomes implementable in the smallest equilibrium
is not closed in general, and their designer optima are approached but not attained; their Supplement B.1 compares
a public-signal value 9/7 with a private-signal value 3/2. Their characterization assumes a dominance state, which
the games here do not have. What is new here is non-closedness caused by conditional independence, with the
correlated regime reaching the same target exactly; the alphabet rates and the prices of a fixed alphabet; the
repair by one public bit; and the strict ordering of the three designer values. The number, entropy and
dependence of private messages, and the hidden randomness behind them, with arbitrary joint signals are studied in six companion texts by the same author
(Zenodo, 2026; DOIs 10.5281/zenodo.25105024, 10.5281/zenodo.25105734, 10.5281/zenodo.25105799,
10.5281/zenodo.25105864, 10.5281/zenodo.25107860 and 10.5281/zenodo.25108196); the paper says how its weighting of the costs differs.

## Limits

- Binary actions and two states; apart from the three-player example, two players. The designer values concern
  one rational game and one payoff.
- Claim R is not proved. The upper endpoint 1.40434902 for W_pub and the public upper label rate hold under it;
  no lower bound on the number of labels in the public regime is claimed. The strict ordering 7/5 < W_pub < 29/20
  does not depend on Claim R.
- The constants in the order statements are not computed, and the short horizons are not quantified; only the
  rational fixture is shown to be admissible.
- No program tests a lower bound, a nonattainment statement or Claim R. `check_exact_correlation.py` checks upper
  bounds only; `check_public_bit.py` checks the rational example, not the general proposition, which rests on its
  proof; the three-player programs certify the origin data only.
- The C++ program `check_integer_intervals.cpp` was not compiled for this text. Its computation was run in the
  Python version `check_integer_intervals.py`.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The Python programs need Python 3 and use only the standard library. Five use exact rational arithmetic; the
interval program uses Python integers and no floating point. Run every command from the folder `code/`:

- `python3 -I check_rational_charts.py` (about 3 seconds): the rational target, the three-label correlated chart
  and five palindromic product designs of Section 3.
- `python3 -I check_exact_correlation.py` (about a second): the exact correlated designs of Section 5 for
  M = 8, 16, 32, with upper bounds on the dependence and seed costs.
- `python3 -I check_public_bit.py` (under a second): every number of the exact two-label example of Section 6.
- `python3 -I check_three_player_origin.py` and `python3 -I check_sharp_rate.py` (about a second each): the origin
  data of Section 8, derived in two ways.
- `python3 -I check_integer_intervals.py` (about 40 seconds): the interval enclosure of the tight-family value of
  Section 7.4. The saved output was produced by this Python version; its first six lines agree exactly with the
  output file that came with the C++ program `check_integer_intervals.cpp`, which performs the same computation
  with 64-bit and 128-bit integers.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex independent_signals.tex` three times in `paper/`. The reference list is written
out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
the results and proofs were obtained mainly with Astra 6.2; Claude Fable 5.2 was used for further checks and
corrections. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any
errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *When Independent Signals Cannot Reach the Limit.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25108505 (all versions); https://github.com/tatashbar/independent-signals-cannot-reach-the-limit.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
