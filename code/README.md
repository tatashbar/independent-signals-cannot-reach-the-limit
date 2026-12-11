# Code

Five self-contained Python 3 programs, one C++ program, and a Python version of the C++ computation. The Python
programs use only the standard library. Five of them compute in exact rational arithmetic (`fractions.Fraction`);
`check_integer_intervals.py` computes with Python integers on the dyadic grid 2^-50, rounding every interval
outward, and uses no floating point. No program reads or writes data files and none uses the network. The saved
output of each program is in `outputs/`, under the name of the program; the first line of each file is the
command and the last three lines are the timing reported by the shell.

The asymptotic statements of the paper, its nonattainment statements and its lower bounds are established by its
proofs. The programs check the rational examples, finite instances of the constructions, and the enclosure of the
tight-family value. No program tests a lower bound, a nonattainment statement or Claim R of Section 7.3.

Run times below were measured with Python 3.11 on a Windows 11 machine. Run every command from this folder. The
saved outputs were made with `python3 -I -B`.

To compare a new run with a saved output, drop the first line and the last four lines (a blank line and the
timing) of the saved file. On Windows the outputs end lines with CRLF; use `diff -u --strip-trailing-cr`.

## check_rational_charts.py

Command: `python3 -I check_rational_charts.py` (about 3 seconds).

What it checks: the rational target y = 799/265335 at x = 1/100 of Section 3.3; the three-label correlated chart
of Section 3.3, with margin M = 1/265335, both rank numerators equal to M/2, and, by its own least-equilibrium
iteration from all-low, an induced full law equal to the target; five finite product designs with
n = 1, 2, 4, 8, 16 palindromic cells, with their least equilibria and total variation errors, and the assertion
that the error falls by a factor between 3 and 5 when n doubles. The printed "scaled TV error" is n^2 times the
error.

What it does not check: the product designs discount the funding conversion by 1 - 1/(10^4 n^2), while the text
of Section 3.1 uses 1 - 1/(n^2 + 1); any discount 1 - Theta(n^-2) gives the same order. It does not check that no
independent design reaches the target, or any lower bound.

Last line of output: `PASS`.

## check_exact_correlation.py

Command: `python3 -I check_exact_correlation.py` (about a second).

What it checks: for M = 8, 16, 32, the construction of Section 5: the discounted palindromic chart, the four
chronological groups J1 < I2 < I1 < J2, the restored unfavorable masses and the rank-one updates. It checks that
every scheduled row is strict, that the low rows are strictly negative, that the binary-seed decomposition is
exact with nonnegative components, and that the target action law is exact. It prints ceilings of M^2 q,
M^4 chi^2 and M^2 times the informative-cost bound, which all stay bounded.

What it does not check: the lower bounds of Theorem 3. The relative entropy is bounded through chi-squared, in
nats; the paper counts bits, which differ by the factor 1/ln 2.

Last line of output: `PASS: signed corrections, exact action law, conditional product components`.

## check_public_bit.py

Command: `python3 -I check_public_bit.py` (under a second).

What it checks: every number of the exact two-label example at the end of Section 6: the tight masses 3/500 and
101/66500, the average 601/199500 and its excess 11/8844500 over the target, the factor 79900/79933, the strict
high numerators 99/39966500 and 99/159866000, both strict low rows, and the exact equality of the mixed full laws
with the product target in both states.

What it does not check: Proposition 4 itself, which rests on its proof (an implicit function argument).

Last line of output: `PASS: public Bayes plausibility; strict planned highs and terminal lows; exact full state-action laws`.

## check_three_player_origin.py

Command: `python3 -I check_three_player_origin.py` (about a second).

What it checks: the origin data of Section 8 from hand-coded gradients and Hessians of the gain ratios: the
costate with pV_i = 0 and p[V_i, V_j] = 0, S_F = -447/1000, S_J = 112699/616000, the initial controls
(112699, 137676, 137676)/388051, and the three quadratic forms of the table, each positive definite.

What it does not check: the comparison at a positive horizon, which is analytic; it samples no trajectory.

Last line of output: `PASS: every pure vertex quadratic form is strictly positive`.

## check_sharp_rate.py

Command: `python3 -I check_sharp_rate.py` (about a second).

What it checks: the same origin data, derived a second way with rational second-order jets and without shared
code; the first and all ordered second integrals of the five-segment palindrome of Section 8, for the singular
shares and for a nonsymmetric block; and the exact identity behind the bound c^2 l^3 / 12 on a pure segment.

What it does not check: any positive time interval, actual strategy error or global comparison.

Last line of output: `pure-axis linear extremal: exact c^2*l^3/12 identity and cubic aggregation control`.

## check_integer_intervals.py and check_integer_intervals.cpp

Command: `python3 -I check_integer_intervals.py` (about 40 seconds). The C++ file would be built with
`g++ -std=c++17 -O2 -Wall -Wextra check_integer_intervals.cpp -o check_integer_intervals` and needs signed
128-bit integers; assertions must stay enabled (the file refuses NDEBUG).

What it checks: the interval enclosure of Section 7.4. It evaluates the closed form of the tight family (a pure
leg, a tight hold and a pure leg) over the posterior odds r in [1, 4] and the first-leg factor alpha in [3/4, 1]
for the four choices of first and last actor, with first-order interval differentiation and centered forms, and
rejects or bisects boxes until none can exceed 1.40434902 on the feasible set. It checks that the witness
r = 3.12882, alpha = 0.83111124 is strictly feasible with value above 1.40434901. Logarithms use 13 terms of the
atanh series and exponentials a degree-22 Taylor polynomial with four squarings, each with an outward bound on the
omitted tail. The Python version performs the computation of the C++ file line by line with Python integers; it
also asserts every range the C++ file needs, including endpoint products below 2^122 in magnitude.

The saved output `outputs/check_integer_intervals.txt` was produced by the Python version. Its first six lines,
including the box counts 498, 2794, 414 and 262, agree exactly with the output file that came with the C++
program; a seventh line, added in the Python version, says that the upper bound is certified for the tight family
and bounds the public supremum only under Claim R. The C++ file was not compiled for this text.

What it does not check: Claim R, that is, that no other public design does better than the tight family; the
reductions to r in [1, 4] and to full favorable adoption, which are proved in Section 7.3; the approximation of
the relaxed witness by finite strict designs.

Last line of output: `note: the upper bound is certified for the tight family; it bounds the public supremum under Claim R of the paper`.
